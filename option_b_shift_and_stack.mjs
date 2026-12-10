// Option B: Real Multi-Epoch Shift-and-Stack (Calibrated on REAL 90377 Sedna in Pan-STARRS1)
// + optical injection test in a real Milky Way field + joint optical/mm-wave FORECAST (mm noise assumed, no mm data read)

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DATA_DIR = path.join(__dirname, "data_opt_b");
const OUT_DIR = process.env.PLANET9_OUT_DIR || path.join(__dirname, "results");
if (!fs.existsSync(OUT_DIR)) fs.mkdirSync(OUT_DIR, { recursive: true });

// Minimal big-endian FITS reader (primary HDU only).
// Supports BITPIX 8/16/32/-32/-64, BLANK -> NaN, phys = BZERO + BSCALE*raw and the PS1 asinh
// ("BSOFTEN"/"BOFFSET") linearisation: flux = BOFFSET + BSOFTEN * 2*sinh(phys * ln(10)/2.5).
// ponytail: primary HDU only (no extensions / tile compression) — throws instead of guessing.
export function parseFITS(buf) {
  const header = {};
  let offset = 0;
  let foundEnd = false;
  while (offset + 2880 <= buf.length && !foundEnd) {
    for (let i = 0; i < 36; i++) {
      const card = buf.toString("ascii", offset + i * 80, offset + (i + 1) * 80);
      const key = card.slice(0, 8).trim();
      if (key === "END") {
        foundEnd = true;
        break;
      }
      if (card[8] !== "=" || card[9] !== " ") continue;
      const rest = card.slice(10).trim();
      if (rest.startsWith("'")) {
        // FITS string: ends at the first lone quote ('' is an escaped quote); "/" inside quotes is data
        let s = "";
        for (let j = 1; j < rest.length; j++) {
          if (rest[j] === "'") {
            if (rest[j + 1] === "'") { s += "'"; j++; continue; }
            break;
          }
          s += rest[j];
        }
        header[key] = s.trimEnd();
      } else {
        const valStr = rest.split("/")[0].trim();
        if (valStr === "T" || valStr === "F") header[key] = valStr === "T";
        else {
          const num = Number(valStr);
          header[key] = valStr === "" || Number.isNaN(num) ? valStr : num;
        }
      }
    }
    offset += 2880;
  }
  if (!foundEnd) throw new Error("FITS: END card not found");

  const bitpix = header.BITPIX;
  const nx = header.NAXIS1 || 0;
  const ny = (header.NAXIS || 0) >= 2 ? header.NAXIS2 : 1;
  const nPix = nx * ny;
  const readers = {
    8: [1, (o) => buf.readUInt8(o)],
    16: [2, (o) => buf.readInt16BE(o)],
    32: [4, (o) => buf.readInt32BE(o)],
    [-32]: [4, (o) => buf.readFloatBE(o)],
    [-64]: [8, (o) => buf.readDoubleBE(o)],
  };
  const rd = readers[bitpix];
  if (!rd) throw new Error(`FITS: unsupported BITPIX=${bitpix}`);
  const [nb, read] = rd;
  if (offset + nPix * nb > buf.length) throw new Error("FITS: data unit truncated");

  const bzero = typeof header.BZERO === "number" ? header.BZERO : 0;
  const bscale = typeof header.BSCALE === "number" ? header.BSCALE : 1;
  const blank = bitpix > 0 && typeof header.BLANK === "number" ? header.BLANK : undefined;
  const asinh = typeof header.BSOFTEN === "number" && typeof header.BOFFSET === "number";
  const data = new Float64Array(nPix);
  for (let i = 0; i < nPix; i++) {
    const raw = read(offset + i * nb);
    if (blank !== undefined && raw === blank) { data[i] = NaN; continue; }
    let v = bzero + bscale * raw;
    if (asinh) v = header.BOFFSET + header.BSOFTEN * 2 * Math.sinh((v * Math.LN10) / 2.5);
    data[i] = v;
  }
  return { header, nx, ny, data, asinhLinearized: asinh };
}

function readFITS(filePath) {
  return parseFITS(fs.readFileSync(filePath));
}

// TAN WCS: (raDeg, decDeg) -> 0-based pixel (x, y)
function wcsSkyToPixel(header, raDeg, decDeg) {
  const deg2rad = Math.PI / 180;
  const ra0 = header.CRVAL1 * deg2rad;
  const dec0 = header.CRVAL2 * deg2rad;
  const ra = raDeg * deg2rad;
  const dec = decDeg * deg2rad;

  const dRa = ra - ra0;
  const cosDec = Math.cos(dec);
  const sinDec = Math.sin(dec);
  const cosDec0 = Math.cos(dec0);
  const sinDec0 = Math.sin(dec0);
  const cosDRa = Math.cos(dRa);

  const denom = sinDec0 * sinDec + cosDec0 * cosDec * cosDRa;
  const xi = ((cosDec * Math.sin(dRa)) / denom) / deg2rad; // deg East
  const eta = ((cosDec0 * sinDec - sinDec0 * cosDec * cosDRa) / denom) / deg2rad; // deg North

  const cdelt1 = header.CDELT1 || 6.9444446e-5;
  const cdelt2 = header.CDELT2 || 6.9444446e-5;
  const pc11 = header.PC001001 ?? (cdelt1 < 0 ? 1 : -1);
  const pc22 = header.PC002002 ?? 1;

  // FITS CRPIX is 1-based -> subtract 1 for 0-based JS index
  const x = (header.CRPIX1 - 1) + xi / (pc11 * cdelt1);
  const y = (header.CRPIX2 - 1) + eta / (pc22 * cdelt2);
  return { x, y };
}

// Robust median & MAD-based sigma ignoring NaNs
function robustStats(arr) {
  const vals = [];
  for (let i = 0; i < arr.length; i++) {
    const v = arr[i];
    if (Number.isFinite(v)) vals.push(v);
  }
  if (vals.length === 0) return { median: 0, sigma: 1, validFrac: 0 };
  vals.sort((a, b) => a - b);
  const med = vals[Math.floor(vals.length / 2)];
  const absDev = vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b);
  const mad = absDev[Math.floor(absDev.length / 2)];
  return { median: med, sigma: Math.max(1e-9, 1.4826 * mad), validFrac: vals.length / arr.length };
}

// Fit robust flux scale alpha between sky-subtracted warp and sky-subtracted stack (so stationary stars cancel cleanly!)
function computeDifferenceImage(warpFits, stackFits) {
  const { nx, ny, data: w } = warpFits;
  const sw = robustStats(w);
  const diff = new Float32Array(nx * ny);

  if (!stackFits) {
    for (let i = 0; i < nx * ny; i++) diff[i] = Number.isFinite(w[i]) ? w[i] - sw.median : NaN;
    return { diff, sigma: sw.sigma, scale: 0, validFrac: sw.validFrac };
  }

  const s = stackFits.data;
  const ss = robustStats(s);

  // Estimate linear scale factor alpha from EXPTIME ratio, refined with bright stationary pixels (> 5 sigma in stack)
  let alpha = (warpFits.header.EXPTIME || 40) / (stackFits.header.EXPTIME || 900);
  const ratios = [];
  for (let i = 0; i < nx * ny; i++) {
    if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) continue;
    const sv = s[i] - ss.median;
    const wv = w[i] - sw.median;
    if (sv > 8 * ss.sigma && sv < 50000 && wv > 3 * sw.sigma) {
      ratios.push(wv / sv);
    }
  }
  if (ratios.length >= 15) {
    ratios.sort((a, b) => a - b);
    alpha = ratios[Math.floor(ratios.length / 2)];
  }

  // Subtract scaled static stack; mask very bright star cores (where PSF mismatch leaves dipole residuals)
  for (let i = 0; i < nx * ny; i++) {
    if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) {
      diff[i] = NaN;
      continue;
    }
    const sv = s[i] - ss.median;
    if (sv > 60 * ss.sigma) {
      diff[i] = NaN; // mask saturated/very bright static star core
      continue;
    }
    diff[i] = (w[i] - sw.median) - alpha * sv;
  }
  const sd = robustStats(diff);
  // Re-center residual median to 0
  for (let i = 0; i < nx * ny; i++) {
    if (Number.isFinite(diff[i])) diff[i] -= sd.median;
  }
  return { diff, sigma: sd.sigma, scale: alpha, validFrac: sd.validFrac, rawWarpMedian: sw.median, rawStackMedian: ss.median };
}

// 2D Gaussian matched filter (returns SNR map + convolved flux map)
function gaussianMatchedFilter(img, nx, ny, sigmaPx = 1.9, pixelNoise = 1.0) {
  const rad = Math.ceil(3.5 * sigmaPx);
  const kSize = 2 * rad + 1;
  const kernel = new Float32Array(kSize * kSize);
  let kSum2 = 0;
  let kSum = 0;
  for (let dy = -rad; dy <= rad; dy++) {
    for (let dx = -rad; dx <= rad; dx++) {
      const g = Math.exp(-0.5 * (dx * dx + dy * dy) / (sigmaPx * sigmaPx));
      kernel[(dy + rad) * kSize + (dx + rad)] = g;
      kSum += g;
      kSum2 += g * g;
    }
  }

  const snrMap = new Float32Array(nx * ny);
  const fluxMap = new Float32Array(nx * ny);

  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      let acc = 0;
      let w2 = 0;
      for (let dy = -rad; dy <= rad; dy++) {
        const yy = y + dy;
        if (yy < 0 || yy >= ny) continue;
        for (let dx = -rad; dx <= rad; dx++) {
          const xx = x + dx;
          if (xx < 0 || xx >= nx) continue;
          const v = img[yy * nx + xx];
          if (!Number.isFinite(v)) continue;
          const kv = kernel[(dy + rad) * kSize + (dx + rad)];
          acc += v * kv;
          w2 += kv * kv;
        }
      }
      if (w2 > 0.3 * kSum2) {
        snrMap[y * nx + x] = acc / (pixelNoise * Math.sqrt(w2));
        fluxMap[y * nx + x] = (acc / w2) * kSum; // total PSF-fitted integrated counts
      } else {
        snrMap[y * nx + x] = NaN;
        fluxMap[y * nx + x] = NaN;
      }
    }
  }
  return { snrMap, fluxMap, kSum, kSum2 };
}

// Re-normalise a matched-filter SNR map by the robust median/MAD of its own background pixels
// (interior [edge, n-edge), excluding r < excl around (cx, cy)). Used identically for single epochs and the stack,
// so forced photometry at a known position is compared with the same noise estimator.
function empiricalSnrMap(snrMap, nx, ny, cx, cy, excl = 10, edge = 10) {
  const bg = [];
  for (let y = edge; y < ny - edge; y++) {
    for (let x = edge; x < nx - edge; x++) {
      if (Math.hypot(x - cx, y - cy) < excl) continue;
      const v = snrMap[y * nx + x];
      if (Number.isFinite(v)) bg.push(v);
    }
  }
  const st = robustStats(bg);
  const out = new Float32Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) out[i] = Number.isFinite(snrMap[i]) ? (snrMap[i] - st.median) / st.sigma : NaN;
  return out;
}

// Bilinear interpolation sample at fractional (x, y)
function sampleBilinear(img, nx, ny, x, y) {
  const x0 = Math.floor(x);
  const y0 = Math.floor(y);
  if (x0 < 0 || y0 < 0 || x0 + 1 >= nx || y0 + 1 >= ny) return NaN;
  const fx = x - x0;
  const fy = y - y0;
  const v00 = img[y0 * nx + x0];
  const v10 = img[y0 * nx + (x0 + 1)];
  const v01 = img[(y0 + 1) * nx + x0];
  const v11 = img[(y0 + 1) * nx + (x0 + 1)];
  if (!Number.isFinite(v00) || !Number.isFinite(v10) || !Number.isFinite(v01) || !Number.isFinite(v11)) return NaN;
  return (1 - fy) * ((1 - fx) * v00 + fx * v10) + fy * ((1 - fx) * v01 + fx * v11);
}

// Planck thermal flux in mJy for a planet of radius R_earth, T (K), dist (AU) at frequency nu_ghz
function planetThermalFluxMjy(R_earth, T, D_au, nu_ghz) {
  const h = 6.62607015e-34;
  const k = 1.380649e-23;
  const c = 2.99792458e8;
  const AU = 1.495978707e11;
  const RE = 6.371e6;
  const nu = nu_ghz * 1e9;
  const x = (h * nu) / (k * T);
  const B = ((2 * h * nu * nu * nu) / (c * c)) / (Math.exp(x) - 1);
  const theta = (R_earth * RE) / (D_au * AU);
  const omega = Math.PI * theta * theta;
  return ((B * omega) / 1e-26) * 1000;
}

function main() {
  const manifest = JSON.parse(fs.readFileSync(path.join(DATA_DIR, "manifest.json"), "utf8"));
  console.log("=== EXPERIMENT 1: REAL MULTI-EPOCH SHIFT-AND-STACK ON 90377 SEDNA (Pan-STARRS1) ===");

  const nx = 120, ny = 120;
  const frames = [];

  for (const rec of manifest.sedna) {
    const warpFits = readFITS(path.join(DATA_DIR, rec.warpFile));
    const stackFits = rec.stackFile ? readFITS(path.join(DATA_DIR, rec.stackFile)) : null;
    const sednaPx = wcsSkyToPixel(warpFits.header, rec.sednaRa, rec.sednaDec);
    const diffRes = computeDifferenceImage(warpFits, stackFits);

    // Check validity (some PS1 warps can fall on chip gaps with lots of NaNs)
    if (diffRes.validFrac < 0.5) {
      console.log(`  Skipping epoch ${rec.index} (${rec.dateStr}, ${rec.filter}) — chip gap (valid=${(diffRes.validFrac * 100).toFixed(0)}%)`);
      continue;
    }

    const mf = gaussianMatchedFilter(diffRes.diff, nx, ny, 1.9, diffRes.sigma);
    // Forced photometry at the known (JPL) position, noise from the same empirical MF-background estimator as the stack
    const empSnr = empiricalSnrMap(mf.snrMap, nx, ny, sednaPx.x, sednaPx.y);
    const snrAtSedna = sampleBilinear(empSnr, nx, ny, sednaPx.x, sednaPx.y);
    const fluxAtSedna = sampleBilinear(mf.fluxMap, nx, ny, sednaPx.x, sednaPx.y);
    const exptime = warpFits.header.EXPTIME || 40;

    frames.push({
      rec,
      warpFits,
      stackFits,
      sednaPx,
      diff: diffRes.diff,
      sigma: diffRes.sigma,
      snrMap: empSnr,
      snrAtSedna,
      fluxAtSedna,
      exptime,
    });
    console.log(
      `  Epoch ${String(rec.index).padStart(2)} | ${rec.dateStr.slice(0, 11)} | ${rec.filter}-band (${exptime}s) | Sedna px=(${sednaPx.x.toFixed(1)}, ${sednaPx.y.toFixed(1)}) | single-epoch SNR = ${Number.isFinite(snrAtSedna) ? snrAtSedna.toFixed(2) : "NaN"} sigma`
    );
  }

  console.log(`\nUsable real single-epoch PS1 frames for Sedna: ${frames.length}`);

  // Compute shift-and-stack image in Sedna's co-moving frame!
  // Each cutout is already centered at (sednaRa - 3.5", sednaDec + 2.5"), so shifting each frame by the sub-pixel WCS
  // alignment aligns Sedna's co-moving frame across ALL 2010-2012 epochs while stationary objects smear out!
  // We place Sedna's expected co-moving position at reference (refX, refY) = mean of sednaPx (~46, 50)
  const refX = frames.reduce((a, f) => a + f.sednaPx.x, 0) / frames.length;
  const refY = frames.reduce((a, f) => a + f.sednaPx.y, 0) / frames.length;

  // Stack normalized difference frames (inverse-variance weighted + 3-sigma outlier rejection per pixel to kill cosmic rays!)
  const stackedDiff = new Float32Array(nx * ny);
  const stackedWeight = new Float32Array(nx * ny);

  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      const vals = [];
      for (const f of frames) {
        // Sub-pixel alignment to common co-moving frame
        const sx = x + (f.sednaPx.x - refX);
        const sy = y + (f.sednaPx.y - refY);
        const v = sampleBilinear(f.diff, nx, ny, sx, sy);
        if (Number.isFinite(v)) {
          // Normalize each frame to unit noise (v / sigma), or inverse-variance weighted
          vals.push({ z: v / f.sigma, v, w: 1 / (f.sigma * f.sigma) });
        }
      }
      if (vals.length < 3) {
        stackedDiff[y * nx + x] = NaN;
        continue;
      }
      // Sigma-clip cosmic rays / single-frame artifacts using median of z
      const zs = vals.map((o) => o.z).sort((a, b) => a - b);
      const medZ = zs[Math.floor(zs.length / 2)];
      let sumZ = 0;
      let count = 0;
      for (const o of vals) {
        if (Math.abs(o.z - medZ) <= 4.0) {
          sumZ += o.z;
          count++;
        }
      }
      stackedDiff[y * nx + x] = count > 0 ? sumZ / Math.sqrt(count) : NaN;
      stackedWeight[y * nx + x] = count;
    }
  }

  // Re-normalize stacked noise using robust MAD on the full 120x120 co-moving stack (excluding 10px radius around Sedna)
  const bgVals = [];
  for (let y = 8; y < ny - 8; y++) {
    for (let x = 8; x < nx - 8; x++) {
      if (Math.hypot(x - refX, y - refY) < 10) continue;
      const v = stackedDiff[y * nx + x];
      if (Number.isFinite(v)) bgVals.push(v);
    }
  }
  const bgStats = robustStats(bgVals);
  for (let i = 0; i < nx * ny; i++) {
    if (Number.isFinite(stackedDiff[i])) stackedDiff[i] = (stackedDiff[i] - bgStats.median) / bgStats.sigma;
  }

  // Run 2D Gaussian PSF matched filter on the stacked co-moving image!
  const stackMF = gaussianMatchedFilter(stackedDiff, nx, ny, 1.9, 1.0);
  // Empirically calibrate matched-filter SNR map noise using background pixels (same estimator as single epochs)
  const empSnrMap = empiricalSnrMap(stackMF.snrMap, nx, ny, refX, refY);
  // Forced photometry in the stack at the known co-moving position (like-with-like vs single-epoch forced SNR)
  const forcedStackSnr = sampleBilinear(empSnrMap, nx, ny, refX, refY);

  // Blind peak finder (position recovery only — a max over ~10^4 px is biased high, so NOT used for the gain) across the entire interior [10..110, 10..110]!
  let bestPeak = { snr: -Infinity, x: -1, y: -1 };
  let secondBestOutside = { snr: -Infinity, x: -1, y: -1 };
  for (let y = 10; y < ny - 10; y++) {
    for (let x = 10; x < nx - 10; x++) {
      const s = empSnrMap[y * nx + x];
      if (!Number.isFinite(s)) continue;
      if (s > bestPeak.snr) bestPeak = { snr: s, x, y };
      if (Math.hypot(x - refX, y - refY) > 10 && s > secondBestOutside.snr) {
        secondBestOutside = { snr: s, x, y };
      }
    }
  }

  const errPx = Math.hypot(bestPeak.x - refX, bestPeak.y - refY);
  const errArcsec = errPx * 0.25;
  const singleEpochSnrs = frames.map((f) => f.snrAtSedna).filter((v) => Number.isFinite(v));
  const medSingleSnr = robustStats(singleEpochSnrs).median;
  const sqrtN = Math.sqrt(frames.length);
  // Equal-weight z-stack (sum z / sqrt(N)) => expected stacked SNR = sum(single SNR) / sqrt(N)
  const expectedStackSnr = singleEpochSnrs.reduce((a, b) => a + b, 0) / Math.sqrt(Math.max(1, singleEpochSnrs.length));
  const snrGain = forcedStackSnr / medSingleSnr;

  console.log("\n>>> SHIFT-AND-STACK RESULT FOR REAL 90377 SEDNA (forced photometry at known position) <<<");
  console.log(`  Expected Sedna pixel (JPL Horizons + FITS WCS): (${refX.toFixed(2)}, ${refY.toFixed(2)})`);
  console.log(`  Blind peak pixel (position check only):         (${bestPeak.x}, ${bestPeak.y})  [error = ${errPx.toFixed(2)} px = ${errArcsec.toFixed(2)}"], blind peak = ${bestPeak.snr.toFixed(2)} sigma`);
  console.log(`  Median single-epoch forced SNR:                 ${medSingleSnr.toFixed(2)} sigma`);
  console.log(`  Stacked ${frames.length}-epoch forced SNR:                  ${forcedStackSnr.toFixed(2)} sigma  (expected from singles ${expectedStackSnr.toFixed(2)})`);
  console.log(`  Gain (stack / median single) = ${snrGain.toFixed(2)}x vs sqrt(N) = ${sqrtN.toFixed(2)}`);
  console.log(`  Highest noise peak elsewhere in 30"x30" field:  ${secondBestOutside.snr.toFixed(2)} sigma at (${secondBestOutside.x}, ${secondBestOutside.y})`);

  // =========================================================================
  // EXPERIMENT 2: JOINT MULTI-WAVELENGTH PLANET NINE IN REAL MILKY WAY FIELD
  // =========================================================================
  console.log("\n=== EXPERIMENT 2: REAL MILKY WAY PS1 FIELD (optical injection) + JOINT OPTICAL/MM-WAVE FORECAST (assumed mm noise) ===");
  const p9Stacks = {};
  for (const [flt, fname] of Object.entries(manifest.p9Field.stacks)) {
    p9Stacks[flt] = readFITS(path.join(DATA_DIR, fname));
  }
  const p9Frames = [];
  for (const rec of manifest.p9Field.warps) {
    const wFits = readFITS(path.join(DATA_DIR, rec.warpFile));
    const sFits = p9Stacks[rec.filter] || null;
    const diffRes = computeDifferenceImage(wFits, sFits);
    if (diffRes.validFrac >= 0.5) {
      p9Frames.push({ rec, diff: diffRes.diff, sigma: diffRes.sigma, exptime: wFits.header.EXPTIME || 40 });
    }
  }
  const medP9Noise = robustStats(p9Frames.map((f) => f.sigma)).median;
  const medSednaNoise = robustStats(frames.map((f) => f.sigma)).median;
  console.log(`  Loaded ${p9Frames.length} real PS1 warps at P9 Anticenter (RA=90.0, Dec=+23.44).`);
  console.log(`  Real difference-image noise: Sedna field=${medSednaNoise.toFixed(2)} ADU/px | P9 Milky Way field=${medP9Noise.toFixed(2)} ADU/px (ratio=${(medP9Noise / medSednaNoise).toFixed(2)}x)`);

  // Calibrate optical SNR scaling from the REAL Sedna PS1 forced photometry above.
  // ASSUMPTION: Sedna's effective PS1 r/i magnitude during these epochs ~ 20.15 (V=20.95 with assumed red colours).
  const SEDNA_EFF_RI_MAG = 20.15;
  const singlePs1SnrAtMag20p15_inMW = medSingleSnr * (medSednaNoise / medP9Noise);
  const ps1Single5SigmaLimit_MW = SEDNA_EFF_RI_MAG + 2.5 * Math.log10(singlePs1SnrAtMag20p15_inMW / 5.0);
  console.log(`  Calibrated PS1 single-exposure SNR for r/i=20.15 in P9 Milky Way field: ${singlePs1SnrAtMag20p15_inMW.toFixed(2)} sigma (single-warp 5s limit ~ ${ps1Single5SigmaLimit_MW.toFixed(2)} mag)`);

  function p9OpticalVmag(R_earth, albedo, D_au) {
    const R_au = (R_earth * 6.371e6) / 1.495978707e11;
    return -26.74 - 2.5 * Math.log10((albedo * R_au * R_au) / Math.pow(D_au, 4));
  }

  // ---- FORECAST (not a measurement): no ACT/SO/Planck map is read here. mm-wave SNR = model flux / ASSUMED noise. ----
  const ASSUMED = {
    planetRadiusEarth: 2.8, planetTempK: 45, albedo: 0.30, albedoDark: 0.12,
    actNoise220mJy: 4.5, soNoise220mJy: 2.4, soNoise280mJy: 3.0,
    sednaEffRiMag: SEDNA_EFF_RI_MAG,
  };
  const PS1_EPOCHS = p9Frames.length; // actual number of usable P9-field warps
  const jointTable = [];

  console.log(`\n--- FORECAST: Joint Planet Nine sensitivity (optical from real PS1 noise x ${PS1_EPOCHS} warps; mm-wave from ASSUMED noise ACT 4.5 mJy, SO 2.4/3.0 mJy; R=2.8 R_E, T=45 K, p_V=0.30) ---`);
  for (const D of [500, 560, 620, 680, 760, 840]) {
    const vMag = p9OpticalVmag(ASSUMED.planetRadiusEarth, ASSUMED.albedo, D);
    const flux220 = planetThermalFluxMjy(ASSUMED.planetRadiusEarth, ASSUMED.planetTempK, D, 220);
    const flux280 = planetThermalFluxMjy(ASSUMED.planetRadiusEarth, ASSUMED.planetTempK, D, 280);

    const snrOptPS1 = singlePs1SnrAtMag20p15_inMW * Math.pow(10, -0.4 * (vMag - SEDNA_EFF_RI_MAG)) * Math.sqrt(PS1_EPOCHS);
    const snrMmACT = flux220 / ASSUMED.actNoise220mJy;
    const snrMmSO = Math.hypot(flux220 / ASSUMED.soNoise220mJy, flux280 / ASSUMED.soNoise280mJy);
    const snrJoint_PS1_ACT = Math.hypot(snrOptPS1, snrMmACT);
    const snrJoint_PS1_SO = Math.hypot(snrOptPS1, snrMmSO);

    const vMagDark = p9OpticalVmag(ASSUMED.planetRadiusEarth, ASSUMED.albedoDark, D);
    const snrOptPS1Dark = singlePs1SnrAtMag20p15_inMW * Math.pow(10, -0.4 * (vMagDark - SEDNA_EFF_RI_MAG)) * Math.sqrt(PS1_EPOCHS);
    const snrJointDark_PS1_SO = Math.hypot(snrOptPS1Dark, snrMmSO);

    jointTable.push({
      distAU: D,
      vMag: Number(vMag.toFixed(2)),
      vMagDark: Number(vMagDark.toFixed(2)),
      flux220mJy: Number(flux220.toFixed(2)),
      flux280mJy: Number(flux280.toFixed(2)),
      snrOptPS1: Number(snrOptPS1.toFixed(2)),
      snrMmACT: Number(snrMmACT.toFixed(2)),
      snrMmSO: Number(snrMmSO.toFixed(2)),
      snrJoint_PS1_ACT: Number(snrJoint_PS1_ACT.toFixed(2)),
      snrJoint_PS1_SO: Number(snrJoint_PS1_SO.toFixed(2)),
      snrOptPS1Dark: Number(snrOptPS1Dark.toFixed(2)),
      snrJointDark_PS1_SO: Number(snrJointDark_PS1_SO.toFixed(2)),
    });

    console.log(
      `  D=${D} AU | V=${vMag.toFixed(2)} | S_220=${flux220.toFixed(1).padStart(4)} mJy | PS1(${PS1_EPOCHS}ep)=${snrOptPS1.toFixed(2).padStart(5)}s | ACT*=${snrMmACT.toFixed(2).padStart(4)}s | SO*=${snrMmSO.toFixed(2).padStart(5)}s | PS1+ACT*=${snrJoint_PS1_ACT.toFixed(2).padStart(5)}s | PS1+SO*=${snrJoint_PS1_SO.toFixed(2).padStart(5)}s | Dark+SO*=${snrJointDark_PS1_SO.toFixed(2).padStart(5)}s`
    );
  }
  console.log("  (* = forecast from assumed noise, not measured)");

  // Optical-only injection into the REAL P9-field difference images at a STATED target magnitude.
  // Per-frame amplitude (in units of pixel sigma) is derived from the Sedna calibration: predicted single-frame
  // matched-filter SNR s1 = SNR(20.15) * 10^(-0.4 (m - 20.15)); a Gaussian of peak A gives MF SNR = A * sqrt(sum g^2).
  // ponytail: assumes uncorrelated pixel noise; correlated noise shows up as measured < predicted.
  const INJ_TARGET_MAG = 21.5;
  const injX = 72, injY = 44;
  let kSum2 = 0;
  for (let dy = -7; dy <= 7; dy++) for (let dx = -7; dx <= 7; dx++) kSum2 += Math.exp(-(dx * dx + dy * dy) / (1.9 * 1.9));
  const injSnrPerFrame = singlePs1SnrAtMag20p15_inMW * Math.pow(10, -0.4 * (INJ_TARGET_MAG - SEDNA_EFF_RI_MAG));
  const injAmpPerFrame = injSnrPerFrame / Math.sqrt(kSum2);
  const injPredictedStackSnr = injSnrPerFrame * Math.sqrt(p9Frames.length);
  const mwStack = new Float32Array(nx * ny);
  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      let sumZ = 0, cnt = 0;
      const g = Math.exp(-0.5 * ((x - injX) ** 2 + (y - injY) ** 2) / (1.9 * 1.9));
      for (const f of p9Frames) {
        const v = f.diff[y * nx + x];
        if (!Number.isFinite(v)) continue;
        sumZ += v / f.sigma + injAmpPerFrame * g;
        cnt++;
      }
      mwStack[y * nx + x] = cnt >= 3 ? sumZ / Math.sqrt(cnt) : NaN;
    }
  }
  const mwMF = gaussianMatchedFilter(mwStack, nx, ny, 1.9, 1.0);
  const mwEmp = empiricalSnrMap(mwMF.snrMap, nx, ny, injX, injY, 8);
  const mwOptSnrAtInj = mwEmp[injY * nx + injX];
  let mwMaxBg = -Infinity;
  for (let y = 10; y < ny - 10; y++) {
    for (let x = 10; x < nx - 10; x++) {
      if (Math.hypot(x - injX, y - injY) < 8) continue;
      const z = mwEmp[y * nx + x];
      if (Number.isFinite(z) && z > mwMaxBg) mwMaxBg = z;
    }
  }
  console.log(`\n>>> OPTICAL-ONLY INJECTION TEST (real P9-field PS1 difference images, target r/i=${INJ_TARGET_MAG}) <<<`);
  console.log(`  Predicted stacked SNR (${p9Frames.length} frames): ${injPredictedStackSnr.toFixed(2)} sigma | measured at injection: ${mwOptSnrAtInj.toFixed(2)} sigma | max background peak: ${mwMaxBg.toFixed(2)} sigma`);

  // Save results + SVG report
  const summary = {
    generatedAt: new Date().toISOString(),
    experiment1_sedna: {
      usableFrames: frames.length,
      dateRange: [frames[0].rec.dateStr, frames[frames.length - 1].rec.dateStr],
      expectedPixel: { x: Number(refX.toFixed(2)), y: Number(refY.toFixed(2)) },
      blindPeakPixel: { x: bestPeak.x, y: bestPeak.y },
      blindPeakPositionErrorArcsec: Number(errArcsec.toFixed(2)),
      blindPeakSnr: Number(bestPeak.snr.toFixed(2)),
      medianSingleEpochForcedSnr: Number(medSingleSnr.toFixed(2)),
      stackForcedSnr: Number(forcedStackSnr.toFixed(2)),
      expectedStackSnrFromSingles: Number(expectedStackSnr.toFixed(2)),
      snrGain: Number(snrGain.toFixed(2)),
      sqrtN: Number(sqrtN.toFixed(2)),
      highestBackgroundPeakSnr: Number(secondBestOutside.snr.toFixed(2)),
    },
    experiment2_p9_field: {
      realMilkyWayFrames: p9Frames.length,
      noiseRatioMWvsSedna: Number((medP9Noise / medSednaNoise).toFixed(2)),
      calibratedPS1Single5SigmaLimit_MW: Number(ps1Single5SigmaLimit_MW.toFixed(2)),
      opticalInjectionTest: {
        targetMag: INJ_TARGET_MAG,
        predictedStackSnr: Number(injPredictedStackSnr.toFixed(2)),
        measuredSnr: Number(mwOptSnrAtInj.toFixed(2)),
        maxBackgroundPeakSnr: Number(mwMaxBg.toFixed(2)),
      },
      jointForecast: {
        note: "FORECAST only: mm-wave SNR uses assumed map noise, no mm-wave data were read",
        assumptions: { ...ASSUMED, ps1Epochs: PS1_EPOCHS },
        table: jointTable,
      },
    },
  };

  fs.writeFileSync(path.join(OUT_DIR, "option_b_summary.json"), JSON.stringify(summary, null, 2));

  const svg = generateOptionBSVG(frames[0], empSnrMap, nx, ny, refX, refY, bestPeak, summary, jointTable);
  fs.writeFileSync(path.join(OUT_DIR, "option_b_report.svg"), svg);
  console.log("\nSaved Option B JSON summary and SVG visual report to:", OUT_DIR);
}

// Render a 60x60 crop as a compact embedded 24-bit BMP <image> inside SVG (~15 KB total, crisp pixels)
function heatRGB(v, vmin, vmax) {
  if (!Number.isFinite(v)) return [15, 23, 42];
  const t = Math.max(0, Math.min(1, (v - vmin) / (vmax - vmin)));
  if (t < 0.35) {
    const u = t / 0.35;
    return [Math.round(15 + u * 20), Math.round(23 + u * 80), Math.round(42 + u * 115)];
  } else if (t < 0.7) {
    const u = (t - 0.35) / 0.35;
    return [Math.round(35 + u * 200), Math.round(103 + u * 110), Math.round(157 - u * 110)];
  } else {
    const u = (t - 0.7) / 0.3;
    return [Math.round(235 + u * 20), Math.round(213 + u * 42), Math.round(47 + u * 185)];
  }
}

function renderHeatmapSVG(data, nx, ny, px, py, boxSize, vmin, vmax, crop = 60, cx = 60, cy = 60) {
  const half = Math.floor(crop / 2);
  const x0 = Math.max(0, Math.min(nx - crop, Math.round(cx - half)));
  const y0 = Math.max(0, Math.min(ny - crop, Math.round(cy - half)));
  const cell = boxSize / crop;

  const rowStride = Math.ceil((crop * 3) / 4) * 4;
  const imgSize = rowStride * crop;
  const buf = Buffer.alloc(54 + imgSize);
  buf.write("BM", 0);
  buf.writeUInt32LE(54 + imgSize, 2);
  buf.writeUInt32LE(54, 10);
  buf.writeUInt32LE(40, 14);
  buf.writeInt32LE(crop, 18);
  buf.writeInt32LE(crop, 22); // bottom-up BMP: row 0 in BMP = bottom of image = y0 (South), top = North!
  buf.writeUInt16LE(1, 26);
  buf.writeUInt16LE(24, 28);
  buf.writeUInt32LE(imgSize, 34);

  for (let row = 0; row < crop; row++) {
    const iy = y0 + row;
    for (let col = 0; col < crop; col++) {
      const ix = x0 + col;
      const [r, g, b] = heatRGB(data[iy * nx + ix], vmin, vmax);
      const off = 54 + row * rowStride + col * 3;
      buf[off] = b;
      buf[off + 1] = g;
      buf[off + 2] = r;
    }
  }
  const b64 = buf.toString("base64");
  const imgTag = `<image x="${px}" y="${py}" width="${boxSize}" height="${boxSize}" image-rendering="pixelated" href="data:image/bmp;base64,${b64}"/>`;
  return { rects: imgTag, x0, y0, crop, cell };
}

function generateOptionBSVG(firstFrame, stackSnrMap, nx, ny, refX, refY, peak, summary, jointTable) {
  const W = 1120, H = 760;

  // Crop 60x60 px (15"x15") centered around Sedna's region (~50, 50)
  const cropC = { cx: Math.round(refX), cy: Math.round(refY), crop: 60 };
  const box = 270;

  // Panel 1: Real Pan-STARRS1 static sky (stars!)
  const sData = firstFrame.stackFits ? firstFrame.stackFits.data : firstFrame.warpFits.data;
  const sStats = robustStats(sData);
  const hm1 = renderHeatmapSVG(sData, nx, ny, 55, 105, box, sStats.median - 1 * sStats.sigma, sStats.median + 12 * sStats.sigma, cropC.crop, cropC.cx, cropC.cy);

  // Panel 2: Single-epoch difference SNR map (noisy!)
  const hm2 = renderHeatmapSVG(firstFrame.snrMap, nx, ny, 415, 105, box, -2, 10, cropC.crop, cropC.cx, cropC.cy);

  // Panel 3: Multi-epoch Shift-and-Stack SNR map (REAL SEDNA GLOWS!)
  const hm3 = renderHeatmapSVG(stackSnrMap, nx, ny, 775, 105, box, -2, Math.max(12, peak.snr * 0.9), cropC.crop, cropC.cx, cropC.cy);

  const markerPos = (hm, px0, py0, x, y) => {
    const mx = px0 + (x - hm.x0 + 0.5) * hm.cell;
    const my = py0 + (hm.crop - 1 - (y - hm.y0) + 0.5) * hm.cell;
    return { mx, my };
  };
  const m1 = markerPos(hm1, 55, 105, refX, refY);
  const m2 = markerPos(hm2, 415, 105, refX, refY);
  const m3 = markerPos(hm3, 775, 105, peak.x, peak.y);

  const crosshair = (m, col = "#ef4444") =>
    `<circle cx="${m.mx.toFixed(1)}" cy="${m.my.toFixed(1)}" r="13" fill="none" stroke="${col}" stroke-width="1.8" stroke-dasharray="4,3"/>`;

  // Panel 4 (Bottom): Joint Optical + mm-Wave Planet Nine SNR Curves vs Distance
  const p4 = { x: 95, y: 445, w: 960, h: 250 };
  const minD = 485, maxD = 855;
  const maxSnr = 16;
  const xD = (d) => p4.x + ((d - minD) / (maxD - minD)) * p4.w;
  const yS = (s) => p4.y + p4.h - (Math.min(maxSnr, s) / maxSnr) * p4.h;

  const polyline = (key, col, dash = "") => {
    const pts = jointTable.map((r) => `${xD(r.distAU).toFixed(1)},${yS(r[key]).toFixed(1)}`).join(" ");
    const dots = jointTable
      .map((r) => `<circle cx="${xD(r.distAU).toFixed(1)}" cy="${yS(r[key]).toFixed(1)}" r="4" fill="${col}"/>`)
      .join("");
    return `<polyline points="${pts}" fill="none" stroke="${col}" stroke-width="2.6" ${dash ? `stroke-dasharray="${dash}"` : ""}/>${dots}`;
  };

  const xTicks = jointTable
    .map((r) => `<text x="${xD(r.distAU).toFixed(1)}" y="${p4.y + p4.h + 18}" text-anchor="middle" fill="#cbd5e1" font-size="11">${r.distAU} AU</text><text x="${xD(r.distAU).toFixed(1)}" y="${p4.y + p4.h + 33}" text-anchor="middle" fill="#64748b" font-size="10">(V=${r.vMag})</text>`)
    .join("");
  const yTicks = [0, 4, 8, 12, 16]
    .map((v) => `<line x1="${p4.x}" y1="${yS(v).toFixed(1)}" x2="${p4.x + p4.w}" y2="${yS(v).toFixed(1)}" stroke="#334155" stroke-width="1"/><text x="${p4.x - 10}" y="${(yS(v) + 4).toFixed(1)}" text-anchor="end" fill="#94a3b8" font-size="11">${v}σ</text>`)
    .join("");

  const e1 = summary.experiment1_sedna;
  const nEp = summary.experiment2_p9_field.jointForecast.assumptions.ps1Epochs;

  return `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="20" font-weight="700">Option B Pilot: Real Pan-STARRS1 Shift-and-Stack (90377 Sedna) &amp; Joint Optical + mm-Wave Planet Nine</text>
  <text x="${W / 2}" y="55" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="12.5">Calibration on REAL Sedna (${e1.usableFrames} epochs ${e1.dateRange[0].slice(0, 4)}-${e1.dateRange[1].slice(0, 4)}) -> forced stack SNR ${e1.stackForcedSnr}σ (blind-peak offset ${e1.blindPeakPositionErrorArcsec}")</text>

  <!-- Panel 1 -->
  <text x="55" y="92" fill="#e2e8f0" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="600">1. Static PS1 Stack (Background Sky)</text>
  <rect x="53" y="103" width="${box + 4}" height="${box + 4}" fill="none" stroke="#475569" stroke-width="1.5"/>
  ${hm1.rects}
  ${crosshair(m1, "#38bdf8")}
  <text x="55" y="394" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="11">Moving Sedna disappears in static coadd (15"×15")</text>

  <!-- Panel 2 -->
  <text x="415" y="92" fill="#e2e8f0" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="600">2. Single ${firstFrame.exptime}s Warp Diff (Epoch 0)</text>
  <rect x="413" y="103" width="${box + 4}" height="${box + 4}" fill="none" stroke="#475569" stroke-width="1.5"/>
  ${hm2.rects}
  ${crosshair(m2, "#facc15")}
  <text x="415" y="394" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="11">Median single-epoch forced SNR = ${e1.medianSingleEpochForcedSnr}σ (star-subtracted)</text>

  <!-- Panel 3 -->
  <text x="775" y="92" fill="#22c55e" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="700">3. ${e1.usableFrames}-Epoch Shift-and-Stack (REAL SEDNA!)</text>
  <rect x="773" y="103" width="${box + 4}" height="${box + 4}" fill="none" stroke="#22c55e" stroke-width="2"/>
  ${hm3.rects}
  ${crosshair(m3, "#22c55e")}
  <text x="775" y="394" fill="#86efac" font-family="Segoe UI, Arial, sans-serif" font-size="11">Forced = ${e1.stackForcedSnr}σ (gain ${e1.snrGain}× vs √N=${e1.sqrtN} | max noise = ${e1.highestBackgroundPeakSnr}σ)</text>

  <!-- Panel 4 -->
  <rect x="45" y="415" width="1030" height="330" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="65" y="436" fill="#f1f5f9" font-family="Segoe UI, Arial, sans-serif" font-size="13.5" font-weight="600">4. FORECAST (mm-wave noise ASSUMED, no mm data read): Planet Nine SNR vs Distance — Optical vs mm vs Joint</text>
  ${yTicks}
  ${xTicks}
  <line x1="${p4.x}" y1="${yS(8).toFixed(1)}" x2="${p4.x + p4.w}" y2="${yS(8).toFixed(1)}" stroke="#ef4444" stroke-dasharray="6,4" stroke-width="1.5"/>
  <text x="${p4.x + p4.w - 6}" y="${(yS(8) - 6).toFixed(1)}" text-anchor="end" fill="#fca5a5" font-family="Segoe UI, Arial, sans-serif" font-size="11">8σ Blind Discovery Threshold</text>
  ${polyline("snrOptPS1", "#38bdf8", "5,4")}
  ${polyline("snrMmACT", "#f59e0b", "4,4")}
  ${polyline("snrJoint_PS1_ACT", "#fb923c")}
  ${polyline("snrJoint_PS1_SO", "#22c55e")}
  ${polyline("snrJointDark_PS1_SO", "#a855f7", "3,3")}

  <!-- Legend -->
  <g font-family="Segoe UI, Arial, sans-serif" font-size="11">
    <rect x="655" y="454" width="388" height="94" rx="6" fill="#0f172a" fill-opacity="0.88" stroke="#334155"/>
    <line x1="668" y1="471" x2="694" y2="471" stroke="#22c55e" stroke-width="2.6"/><text x="702" y="475" fill="#e2e8f0">Joint: PS1 (${nEp} ep, real MW noise) + SO-like (ASSUMED 2.4/3.0 mJy)</text>
    <line x1="668" y1="489" x2="694" y2="489" stroke="#a855f7" stroke-width="2.6" stroke-dasharray="3,3"/><text x="702" y="493" fill="#e2e8f0">Joint (DARK, albedo=0.12): PS1 + SO-like (assumed noise)</text>
    <line x1="668" y1="507" x2="694" y2="507" stroke="#fb923c" stroke-width="2.6"/><text x="702" y="511" fill="#e2e8f0">Joint: PS1 (${nEp} ep) + ACT-like 220 GHz (ASSUMED 4.5 mJy)</text>
    <line x1="668" y1="525" x2="694" y2="525" stroke="#f59e0b" stroke-width="2.6" stroke-dasharray="4,4"/><text x="702" y="529" fill="#e2e8f0">mm-Wave Only: ACT-like 220 GHz (ASSUMED 4.5 mJy)</text>
    <line x1="668" y1="541" x2="694" y2="541" stroke="#38bdf8" stroke-width="2.6" stroke-dasharray="5,4"/><text x="702" y="545" fill="#e2e8f0">Optical Only: PS1 (${nEp} ep, albedo=0.30, real MW noise)</text>
  </g>
</svg>`;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
