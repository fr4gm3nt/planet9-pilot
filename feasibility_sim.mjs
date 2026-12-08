// Astrometric Microlensing Feasibility Study for Planet Nine in Gaia epoch astrometry
// Uses REAL Gaia stars from the patch fetched by probe_schema.mjs (catalogue release, field centre, area and
// star density are all read from that file — the release may be DR3 if DR4 was unavailable).

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DATA_PATH = path.join(__dirname, "data", "gaia_patch_0p1deg.json");
const OUT_DIR = process.env.PLANET9_OUT_DIR || path.join(__dirname, "results");
if (!fs.existsSync(OUT_DIR)) fs.mkdirSync(OUT_DIR, { recursive: true });

// Physical constants
const GM_EARTH_OVER_C2_M = 4.435028687e-3; // meters
const AU_M = 1.495978707e11; // meters
const RAD_TO_MAS = 206264806.24709636;
const RAD_TO_ARCSEC = 206264.80624709636;
const DEG = Math.PI / 180;
// Mission spans per release (config, from the Gaia data-release documentation): DR3 = 34 months, DR4 = 66 months,
// both starting 2014-07-25. Selected in main() from the table probe_schema.mjs actually used.
const GAIA_RELEASES = {
  "Gaia DR3": { startYr: 2014.56, years: 34 / 12 },
  "Gaia DR4": { startYr: 2014.56, years: 66 / 12 },
};
let MISSION_YEARS = NaN; // set in main()
let EPOCH_MID_YR = NaN; // set in main(): absolute epoch (decimal year) of t = 0

// Along-scan parallax factors for a star at (ra, dec) [rad] at time t (yr from EPOCH_MID_YR):
// with (X, Y, Z) the Sun's geocentric equatorial unit vector (= minus Earth's barycentric direction),
//   f_alpha* = X sin(ra) - Y cos(ra),  f_delta = X cos(ra) sin(dec) + Y sin(ra) sin(dec) - Z cos(dec).
// ponytail: circular Earth orbit (Sun longitude 280.46 deg + 360 deg/yr from J2000), 1 AU; fine for a design matrix.
export function parallaxFactors(tYr, raRad, decRad, epochMidYr = EPOCH_MID_YR) {
  const lam = (280.46 + 360 * (epochMidYr + tYr - 2000.0)) * DEG;
  const eps = 23.439291 * DEG;
  const X = Math.cos(lam), Y = Math.sin(lam) * Math.cos(eps), Z = Math.sin(lam) * Math.sin(eps);
  const fa = X * Math.sin(raRad) - Y * Math.cos(raRad);
  const fd = X * Math.cos(raRad) * Math.sin(decRad) + Y * Math.sin(raRad) * Math.sin(decRad) - Z * Math.cos(decRad);
  return [fa, fd];
}

// Deterministic PRNG (Mulberry32) for reproducibility
function mulberry32(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// Compute Einstein radius in milliarcseconds (assuming D_S >> D_L)
function einsteinRadiusMas(massEarth, distAU) {
  const thetaRad = Math.sqrt((4 * GM_EARTH_OVER_C2_M * massEarth) / (AU_M * distAU));
  return thetaRad * RAD_TO_MAS;
}

// Exact astrometric deflection magnitude (mas) for separation sepMas (mas) and thetaE (mas)
function deflectionMas(sepMas, thetaE) {
  const u = sepMas / thetaE;
  return (u / (u * u + 2)) * thetaE;
}

// 5x5 matrix inversion (Gaussian elimination with partial pivoting) for exact 5-param AGIS projection
function invert5x5(M) {
  const n = 5;
  const A = M.map((row, i) => [...row, ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
  for (let col = 0; col < n; col++) {
    let pivot = col;
    for (let r = col + 1; r < n; r++) {
      if (Math.abs(A[r][col]) > Math.abs(A[pivot][col])) pivot = r;
    }
    if (Math.abs(A[pivot][col]) < 1e-18) return null;
    [A[col], A[pivot]] = [A[pivot], A[col]];
    const div = A[col][col];
    for (let j = 0; j < 2 * n; j++) A[col][j] /= div;
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = A[r][col];
      for (let j = 0; j < 2 * n; j++) A[r][j] -= factor * A[col][j];
    }
  }
  return A.map((row) => row.slice(n));
}

// Project out Gaia's 5-parameter astrometric fit (alpha*, delta, mu_alpha*, mu_delta, parallax)
// from an along-scan signal vector s[k] measured at times t[k] (years, centered at 0) and scan angles psi[k]
function projectOut5Param(t, psi, s, raRad, decRad) {
  const K = t.length;
  if (K <= 6) return s.map(() => 0);

  // Design matrix X (K x 5): [sin(psi), cos(psi), t*sin(psi), t*cos(psi), parallax factor AL]
  // AL parallax factor = f_alpha* sin(psi) + f_delta cos(psi) from Earth's position at each transit.
  const X = new Array(K);
  for (let k = 0; k < K; k++) {
    const sp = Math.sin(psi[k]);
    const cp = Math.cos(psi[k]);
    const [fa, fd] = parallaxFactors(t[k], raRad, decRad);
    X[k] = [sp, cp, t[k] * sp, t[k] * cp, fa * sp + fd * cp];
  }

  // Normal matrix XtX (5x5) and Xts (5)
  const XtX = Array.from({ length: 5 }, () => new Array(5).fill(0));
  const Xts = new Array(5).fill(0);
  for (let k = 0; k < K; k++) {
    const row = X[k];
    for (let a = 0; a < 5; a++) {
      Xts[a] += row[a] * s[k];
      for (let b = 0; b < 5; b++) {
        XtX[a][b] += row[a] * row[b];
      }
    }
  }
  const inv = invert5x5(XtX);
  if (!inv) return s;

  const beta = new Array(5).fill(0);
  for (let a = 0; a < 5; a++) {
    for (let b = 0; b < 5; b++) beta[a] += inv[a][b] * Xts[b];
  }

  const resid = new Array(K);
  for (let k = 0; k < K; k++) {
    let fit = 0;
    for (let a = 0; a < 5; a++) fit += X[k][a] * beta[a];
    resid[k] = s[k] - fit;
  }
  return resid;
}

function loadRealStars() {
  const raw = JSON.parse(fs.readFileSync(DATA_PATH, "utf8"));
  const ra0 = raw.center.ra;
  const dec0 = raw.center.dec;
  const cosDec = Math.cos((dec0 * Math.PI) / 180);

  // Convert real stars to local tangent-plane coordinates (x, y) in arcseconds within [-180, +180]
  // And estimate realistic per-transit AL error sigma_AL_transit (mas) directly from Gaia catalog errors
  const stars = [];
  for (const s of raw.stars) {
    if (s.ra_error == null || s.dec_error == null || !s.astrometric_matched_transits || s.astrometric_matched_transits < 10) {
      continue;
    }
    const xArcsec = (s.ra - ra0) * cosDec * 3600;
    const yArcsec = (s.dec - dec0) * 3600;
    // Catalog 1D pos error is roughly sqrt((ra_err^2 + dec_err^2)/2).
    // With N_transits independent 1D AL transits at varied scan angles, sigma_pos ~ sigma_AL_transit * sqrt(2 / N_transits).
    // Also add astrometric_excess_noise in quadrature as systematic floor per transit.
    const posErrMas = Math.sqrt(0.5 * (s.ra_error * s.ra_error + s.dec_error * s.dec_error));
    const excessMas = s.astrometric_excess_noise || 0;
    const nTrans = s.astrometric_matched_transits;
    const sigmaALTransitMas = Math.sqrt(posErrMas * posErrMas * (nTrans / 2) + excessMas * excessMas);

    stars.push({
      id: s.source_id,
      x: xArcsec,
      y: yArcsec,
      g: s.phot_g_mean_mag,
      nTrans,
      posErrMas,
      excessMas,
      ruwe: s.ruwe,
      sigmaALTransitMas,
    });
  }
  return { meta: raw, stars };
}

// Generate Gaia-like transit times (years in [-MISSION_YEARS/2, +MISSION_YEARS/2]) and scan angles for a field
// Gaia scans this sky patch in ~20-25 "visits" over the mission span; each visit has ~2 consecutive transits
// (preceding + following FOV separated by 106.5 min, or consecutive 6h spins) with similar scan angles.
// Crucially, all stars in a small ~0.2 deg patch share nearly the SAME visit epochs (Gaia FOV = 0.7 deg)!
function generateFieldScanSchedule(rng, avgTransits) {
  const nVisits = Math.max(12, Math.round(avgTransits / 2));
  const visits = [];
  for (let v = 0; v < nVisits; v++) {
    // Quasi-periodic Gaia scanning visits (~every 2-3 months with jitter)
    const baseT = -MISSION_YEARS / 2 + ((v + 0.15 + 0.7 * rng()) / nVisits) * MISSION_YEARS;
    const scanAngle = rng() * Math.PI; // [0, pi)
    // Two transits in a visit: preceding/following FOV (106.5 min = 0.000202 yr) or next spin (6h = 0.000685 yr)
    visits.push({ t: baseT, psi: scanAngle });
    visits.push({ t: baseT + (rng() < 0.5 ? 106.5 / 525960 : 360 / 525960), psi: scanAngle + (rng() - 0.5) * 0.02 });
  }
  visits.sort((a, b) => a.t - b.t);
  return visits;
}

// Planet Nine apparent sky position (x_p9 = east, y_p9 = north) in arcseconds at time t (years from EPOCH_MID_YR)
// Includes circular/Keplerian proper motion + Earth's annual parallax via the real parallax factors at the field (ra, dec)
function p9PositionArcsec(t, x0, y0, distAU, inclAngleRad, raRad, decRad) {
  // Orbital speed v ~ sqrt(GM_sun / r) = 2*pi AU/yr / sqrt(r_AU)
  // Angular orbital proper motion (arcsec/yr) = (2*pi / distAU^(3/2)) * RAD_TO_ARCSEC
  const muOrbArcsecYr = ((2 * Math.PI) / Math.pow(distAU, 1.5)) * RAD_TO_ARCSEC;
  // Annual parallax amplitude (arcsec) = RAD_TO_ARCSEC / distAU
  const parArcsec = RAD_TO_ARCSEC / distAU;
  const [fa, fd] = parallaxFactors(t, raRad, decRad);

  const x = x0 + muOrbArcsecYr * Math.cos(inclAngleRad) * t + parArcsec * fa;
  const y = y0 + muOrbArcsecYr * Math.sin(inclAngleRad) * t + parArcsec * fd;
  return [x, y];
}

// Evaluate ONE Monte Carlo trial of Planet Nine crossing a tiled field built from the real Gaia stars
// densityMult lets us test the real field density (1x) and denser fields (3x, 10x)
// field = { raRad, decRad, avgTransits } (from the real patch)
function runTrial(rng, realStars, massEarth, distAU, densityMult, field, captureDetail = false) {
  const thetaE = einsteinRadiusMas(massEarth, distAU);
  const visits = generateFieldScanSchedule(rng, field.avgTransits);
  const K = visits.length;
  const times = visits.map((v) => v.t);
  const psis = visits.map((v) => v.psi);

  // Random direction of orbital motion on the sky (5-25 deg from east); parallax phase follows the real Earth position
  const inclAngleRad = ((15 + (rng() - 0.5) * 20) * Math.PI) / 180;
  const x0 = 0;
  const y0 = 0;

  // Compute P9 positions at every Gaia visit epoch
  const p9Pos = times.map((t) => p9PositionArcsec(t, x0, y0, distAU, inclAngleRad, field.raRad, field.decRad));

  // Bounding box of P9 path + 5 arcsec margin (beyond 5 arcsec, deflection is < ~13 uas for 6.2 M_E)
  const margin = 6.0; // arcsec
  let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
  for (const [px, py] of p9Pos) {
    if (px < minX) minX = px;
    if (px > maxX) maxX = px;
    if (py < minY) minY = py;
    if (py > maxY) maxY = py;
  }
  minX -= margin; maxX += margin;
  minY -= margin; maxY += margin;

  // Tile our real 360" x 360" Gaia patch seamlessly across the bounding box (with random tile shifts/flips
  // to avoid periodic artifacts, preserving the EXACT real spatial density, magnitude & error distribution!)
  const tileSize = 360.0;
  const tx0 = Math.floor(minX / tileSize);
  const tx1 = Math.floor(maxX / tileSize);
  const ty0 = Math.floor(minY / tileSize);
  const ty1 = Math.floor(maxY / tileSize);

  // Number of layers to draw if densityMult > 1 (or fractional via Bernoulli)
  const fullLayers = Math.floor(densityMult);
  const fracLayer = densityMult - fullLayers;

  let totalSnr2 = 0;
  let totalSnr2Raw = 0;
  let maxSingleTransitSnr = 0;
  let maxSingleStarSnr = 0;
  let minSepArcsec = Infinity;
  let nStarsWithSnrGt1 = 0;
  let nStarsWithSnrGt3 = 0;
  const detailedHits = [];

  for (let layer = 0; layer < fullLayers + (fracLayer > 0 ? 1 : 0); layer++) {
    const keepProb = layer < fullLayers ? 1.0 : fracLayer;
    for (let tx = tx0; tx <= tx1; tx++) {
      for (let ty = ty0; ty <= ty1; ty++) {
        // Random shift + flip inside each tile so each tile is an independent realization of the real patch
        const shiftX = rng() * tileSize;
        const shiftY = rng() * tileSize;
        const flipX = rng() < 0.5 ? 1 : -1;
        const flipY = rng() < 0.5 ? 1 : -1;

        for (let si = 0; si < realStars.length; si++) {
          if (keepProb < 1.0 && rng() > keepProb) continue;
          const st = realStars[si];
          const lx = (((st.x * flipX + shiftX) % tileSize) + tileSize) % tileSize;
          const ly = (((st.y * flipY + shiftY) % tileSize) + tileSize) % tileSize;
          const sx = tx * tileSize + lx;
          const sy = ty * tileSize + ly;

          if (sx < minX || sx > maxX || sy < minY || sy > maxY) continue;

          // Quick check: does P9 pass within `margin` arcsec of this star at ANY visit epoch?
          let close = false;
          let starMinSep = Infinity;
          for (let k = 0; k < K; k++) {
            const dx = sx - p9Pos[k][0];
            const dy = sy - p9Pos[k][1];
            const sep = Math.hypot(dx, dy);
            if (sep < starMinSep) starMinSep = sep;
            if (sep < margin) close = true;
          }
          if (starMinSep < minSepArcsec) minSepArcsec = starMinSep;
          if (!close) continue;

          // Compute exact along-scan deflection signal vector s[k] (mas) at all K transits
          const sigAL = new Array(K);
          const sigma = st.sigmaALTransitMas;
          let rawSnr2Star = 0;
          let starPeakTransitSnr = 0;
          let peakShiftMas = 0;

          for (let k = 0; k < K; k++) {
            const dx = sx - p9Pos[k][0];
            const dy = sy - p9Pos[k][1];
            const sepArcsec = Math.hypot(dx, dy);
            const sepMas = Math.max(sepArcsec * 1000, 0.01);
            const dMag = deflectionMas(sepMas, thetaE);
            // Unit vector from lens to star: (dx/sep, dy/sep)
            const ux = dx / (sepArcsec || 1e-9);
            const uy = dy / (sepArcsec || 1e-9);
            // Projection along Gaia scan angle psi[k]
            const proj = ux * Math.sin(psis[k]) + uy * Math.cos(psis[k]);
            const sVal = dMag * proj;
            sigAL[k] = sVal;

            const tSnr = Math.abs(sVal) / sigma;
            rawSnr2Star += tSnr * tSnr;
            if (tSnr > starPeakTransitSnr) {
              starPeakTransitSnr = tSnr;
              peakShiftMas = Math.abs(sVal);
            }
          }

          // Project out Gaia's 5-parameter astrometric solution (position, PM, parallax)
          const residAL = projectOut5Param(times, psis, sigAL, field.raRad, field.decRad);
          let postFitSnr2Star = 0;
          for (let k = 0; k < K; k++) {
            const z = residAL[k] / sigma;
            postFitSnr2Star += z * z;
          }

          totalSnr2Raw += rawSnr2Star;
          totalSnr2 += postFitSnr2Star;
          const starSnr = Math.sqrt(postFitSnr2Star);
          if (starPeakTransitSnr > maxSingleTransitSnr) maxSingleTransitSnr = starPeakTransitSnr;
          if (starSnr > maxSingleStarSnr) maxSingleStarSnr = starSnr;
          if (starSnr >= 1.0) nStarsWithSnrGt1++;
          if (starSnr >= 3.0) nStarsWithSnrGt3++;

          if (captureDetail && starSnr >= 0.3) {
            detailedHits.push({
              x: sx,
              y: sy,
              g: st.g,
              sigmaAL: sigma,
              minSepArcsec: starMinSep,
              peakShiftMas,
              starSnr,
            });
          }
        }
      }
    }
  }

  return {
    totalSnr: Math.sqrt(totalSnr2),
    totalSnrRaw: Math.sqrt(totalSnr2Raw),
    maxSingleStarSnr,
    maxSingleTransitSnr,
    minSepArcsec,
    nStarsWithSnrGt1,
    nStarsWithSnrGt3,
    p9Pos: captureDetail ? p9Pos : null,
    detailedHits: captureDetail ? detailedHits : null,
  };
}

function quantiles(arr) {
  const s = [...arr].sort((a, b) => a - b);
  const q = (p) => s[Math.min(s.length - 1, Math.floor(p * s.length))];
  return {
    p10: q(0.1),
    median: q(0.5),
    p75: q(0.75),
    p90: q(0.9),
    max: s[s.length - 1],
    mean: arr.reduce((a, b) => a + b, 0) / arr.length,
  };
}

function main() {
  const { meta, stars } = loadRealStars();
  const tableUsed = meta.tableUsed || meta.table;
  const release = meta.release || (/gaiadr4/i.test(tableUsed) ? "Gaia DR4" : /gaiadr3/i.test(tableUsed) ? "Gaia DR3" : null);
  const relCfg = GAIA_RELEASES[release];
  if (!relCfg) throw new Error(`Unknown Gaia release for table ${tableUsed}; add it to GAIA_RELEASES`);
  if (release !== "Gaia DR4") console.warn(`WARNING: patch comes from ${tableUsed} (${release}), not DR4 — results are for ${release}.`);
  MISSION_YEARS = relCfg.years;
  EPOCH_MID_YR = relCfg.startYr + relCfg.years / 2;
  const areaDeg2 = meta.area_deg2;
  const density = stars.length / areaDeg2;
  const medTransits = quantiles(stars.map((s) => s.nTrans)).median;
  const raRad = meta.center.ra * DEG, decRad = meta.center.dec * DEG;
  const eps = 23.439291 * DEG;
  const fieldBetaDeg = Math.asin(Math.sin(decRad) * Math.cos(eps) - Math.cos(decRad) * Math.sin(eps) * Math.sin(raRad)) / DEG;
  const field = { raRad, decRad, avgTransits: medTransits };
  const ctx = { release, tableUsed, years: MISSION_YEARS, nStars: stars.length, density, medTransits, center: meta.center, fieldBetaDeg };
  console.log(`Loaded ${stars.length} well-measured real ${release} stars from ${tableUsed} (${meta.mirror})`);
  console.log(`Field center: RA=${meta.center.ra} deg, Dec=${meta.center.dec} deg (ecliptic beta=${fieldBetaDeg.toFixed(2)} deg, Area=${areaDeg2} deg^2, usable density=${density.toFixed(0)} stars/deg^2, median transits=${medTransits})`);

  // Print real per-transit AL error breakdown by G magnitude
  const magBins = [
    [10, 14],
    [14, 16],
    [16, 18],
    [18, 19.5],
    [19.5, 21.5],
  ];
  console.log(`\n--- Real ${release} Star Precision Breakdown (${areaDeg2} deg^2 patch) ---`);
  const binStats = [];
  for (const [lo, hi] of magBins) {
    const sub = stars.filter((s) => s.g >= lo && s.g < hi);
    if (sub.length === 0) continue;
    const errs = quantiles(sub.map((s) => s.sigmaALTransitMas));
    const trans = quantiles(sub.map((s) => s.nTrans));
    binStats.push({ range: `${lo}-${hi}`, count: sub.length, density: sub.length / areaDeg2, medSigmaMas: errs.median, medTransits: trans.median });
    console.log(
      `  G in [${lo.toFixed(1)}, ${hi.toFixed(1)}): ${String(sub.length).padStart(3)} stars (${String(Math.round(sub.length / areaDeg2)).padStart(5)}/deg^2) | median transits = ${trans.median} | median per-transit sigma_AL = ${(errs.median * 1000).toFixed(0)} uas (${errs.median.toFixed(3)} mas)`
    );
  }

  // Run Monte Carlo grid across Masses, Distances, and Galactic densities
  const N_TRIALS = 200;
  const scenarios = [
    // Real downloaded field density (1x)
    { label: "P9 nominal (Anticenter 1x)", mass: 6.2, dist: 460, dens: 1.0 },
    { label: "P9 closer (Anticenter 1x)", mass: 6.2, dist: 300, dens: 1.0 },
    { label: "P9 farther (Anticenter 1x)", mass: 6.2, dist: 650, dens: 1.0 },
    { label: "P9 heavy 10 M_E (Anticenter 1x)", mass: 10.0, dist: 460, dens: 1.0 },
    { label: "P9 heavy closer (Anticenter 1x)", mass: 10.0, dist: 300, dens: 1.0 },
    { label: "Planet X2 2 M_E (Anticenter 1x)", mass: 2.0, dist: 300, dens: 1.0 },
    // Denser fields: real patch replicated 3x / 10x (hypothetical densities)
    { label: "P9 nominal (Dense Plane 3x)", mass: 6.2, dist: 460, dens: 3.0 },
    { label: "P9 nominal (Bulge/Inner MW 10x)", mass: 6.2, dist: 460, dens: 10.0 },
    { label: "P9 heavy 10 M_E (Dense Plane 3x)", mass: 10.0, dist: 460, dens: 3.0 },
    { label: "P9 heavy 10 M_E (Inner MW 10x)", mass: 10.0, dist: 460, dens: 10.0 },
  ];

  console.log(`\n--- Monte Carlo Feasibility Results (${N_TRIALS} trials/scenario, ${MISSION_YEARS.toFixed(2)} yr ${release}, 5-param fit subtracted) ---`);
  const summaryRows = [];
  const rng = mulberry32(20261205);

  for (const sc of scenarios) {
    const thetaE = einsteinRadiusMas(sc.mass, sc.dist);
    const snrs = [];
    const snrsRaw = [];
    const maxStarSnrs = [];
    const minSeps = [];
    let pGt3 = 0, pGt5 = 0, pGt8 = 0;
    let totalMultiStarHits = 0;

    for (let t = 0; t < N_TRIALS; t++) {
      const res = runTrial(rng, stars, sc.mass, sc.dist, sc.dens, field, false);
      snrs.push(res.totalSnr);
      snrsRaw.push(res.totalSnrRaw);
      maxStarSnrs.push(res.maxSingleStarSnr);
      minSeps.push(res.minSepArcsec);
      if (res.totalSnr >= 3) pGt3++;
      if (res.totalSnr >= 5) pGt5++;
      if (res.totalSnr >= 8) pGt8++;
      totalMultiStarHits += res.nStarsWithSnrGt1;
    }

    const qSnr = quantiles(snrs);
    const qStar = quantiles(maxStarSnrs);
    const qSep = quantiles(minSeps);
    const row = {
      ...sc,
      thetaEMas: Number(thetaE.toFixed(2)),
      medianSnr: Number(qSnr.median.toFixed(2)),
      p90Snr: Number(qSnr.p90.toFixed(2)),
      maxSnr: Number(qSnr.max.toFixed(2)),
      medianBestStarSnr: Number(qStar.median.toFixed(2)),
      medianMinSepArcsec: Number(qSep.median.toFixed(2)),
      probGt3: Number(((pGt3 / N_TRIALS) * 100).toFixed(1)),
      probGt5: Number(((pGt5 / N_TRIALS) * 100).toFixed(1)),
      probGt8: Number(((pGt8 / N_TRIALS) * 100).toFixed(1)),
      avgStarsGt1Sigma: Number((totalMultiStarHits / N_TRIALS).toFixed(2)),
    };
    summaryRows.push(row);
    console.log(
      `${sc.label.padEnd(34)} | thE=${thetaE.toFixed(1).padStart(4)} mas | med SNR=${qSnr.median.toFixed(2).padStart(5)} (p90=${qSnr.p90.toFixed(2).padStart(5)}) | P(>5s)=${String(row.probGt5).padStart(5)}% | P(>8s)=${String(row.probGt8).padStart(5)}% | med minSep=${qSep.median.toFixed(2)}"`
    );
  }

  // Capture one illustrative high-SNR trajectory for visualization
  let showcase = null;
  for (let tries = 0; tries < 50; tries++) {
    const candidate = runTrial(rng, stars, 6.2, 460, 1.0, field, true);
    if (!showcase || Math.abs(candidate.totalSnr - 3.5) < Math.abs(showcase.totalSnr - 3.5)) {
      showcase = candidate;
    }
  }

  const report = {
    generatedAt: new Date().toISOString(),
    field: meta.center,
    mirror: meta.mirror,
    table: tableUsed,
    release,
    missionYears: MISSION_YEARS,
    fieldEclipticBetaDeg: Number(fieldBetaDeg.toFixed(3)),
    areaDeg2,
    usableStars: stars.length,
    usableDensityPerDeg2: Math.round(density),
    medianTransits: medTransits,
    binStats,
    scenarios: summaryRows,
    showcaseSummary: {
      totalSnr: showcase.totalSnr,
      maxSingleStarSnr: showcase.maxSingleStarSnr,
      minSepArcsec: showcase.minSepArcsec,
      nDetailedHits: showcase.detailedHits.length,
    },
  };
  fs.writeFileSync(path.join(OUT_DIR, "feasibility_summary.json"), JSON.stringify(report, null, 2));

  // Generate clean SVG visualization of the real data + simulated path + sensitivity bars
  const svg = generateSVG(binStats, summaryRows, showcase, ctx);
  const svgPath = path.join(OUT_DIR, "feasibility_report.svg");
  fs.writeFileSync(svgPath, svg);
  console.log("\nSaved JSON summary and SVG chart to:", OUT_DIR);
}

function generateSVG(binStats, scenarios, showcase, ctx) {
  const W = 1100, H = 740;
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");

  // Panel 1 (Top Left): Trajectory of Planet Nine (6.2 M_E, 460 AU) over the mission span
  const p1 = { x: 60, y: 80, w: 460, h: 270 };
  const pts = showcase.p9Pos;
  let minX = Math.min(...pts.map((p) => p[0])) - 40;
  let maxX = Math.max(...pts.map((p) => p[0])) + 40;
  let minY = Math.min(...pts.map((p) => p[1])) - 40;
  let maxY = Math.max(...pts.map((p) => p[1])) + 40;
  const mapX1 = (x) => p1.x + ((x - minX) / (maxX - minX)) * p1.w;
  const mapY1 = (y) => p1.y + p1.h - ((y - minY) / (maxY - minY)) * p1.h;

  const pathD = pts.map((p, i) => `${i === 0 ? "M" : "L"}${mapX1(p[0]).toFixed(1)},${mapY1(p[1]).toFixed(1)}`).join(" ");
  const starDots = showcase.detailedHits
    .map((h) => {
      const r = Math.min(9, 2.5 + h.starSnr * 2.2);
      const col = h.starSnr >= 2 ? "#f97316" : h.starSnr >= 1 ? "#facc15" : "#38bdf8";
      return `<circle cx="${mapX1(h.x).toFixed(1)}" cy="${mapY1(h.y).toFixed(1)}" r="${r.toFixed(1)}" fill="${col}" fill-opacity="0.85" stroke="#0f172a" stroke-width="0.6"/>`;
    })
    .join("\n");

  // Panel 2 (Top Right): Real Gaia precision by G mag
  const p2 = { x: 580, y: 80, w: 470, h: 270 };
  const maxLogErr = Math.log10(3000);
  const minLogErr = Math.log10(30);
  const bars2 = binStats
    .map((b, i) => {
      const bw = 62;
      const bx = p2.x + 35 + i * 82;
      const errUas = b.medSigmaMas * 1000;
      const frac = Math.max(0.05, Math.min(1, (Math.log10(Math.max(30, errUas)) - minLogErr) / (maxLogErr - minLogErr)));
      const bh = frac * (p2.h - 55);
      const by = p2.y + p2.h - 30 - bh;
      return `
        <rect x="${bx}" y="${by.toFixed(1)}" width="${bw}" height="${bh.toFixed(1)}" rx="4" fill="#38bdf8" fill-opacity="0.85"/>
        <text x="${bx + bw / 2}" y="${(by - 6).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="11">${errUas.toFixed(0)} µas</text>
        <text x="${bx + bw / 2}" y="${p2.y + p2.h - 12}" text-anchor="middle" fill="#94a3b8" font-size="11">G ${esc(b.range)}</text>
        <text x="${bx + bw / 2}" y="${p2.y + p2.h + 2}" text-anchor="middle" fill="#64748b" font-size="10">n=${b.count}</text>
      `;
    })
    .join("\n");

  // Panel 3 (Bottom): Scenario SNR comparison (Median vs P90 + Thresholds at 5σ and 8σ)
  const p3 = { x: 250, y: 415, w: 790, h: 280 };
  const maxSnrAxis = Math.max(12, ...scenarios.map((s) => s.p90Snr)) * 1.08;
  const mapX3 = (v) => p3.x + (Math.min(v, maxSnrAxis) / maxSnrAxis) * p3.w;
  const rowH = p3.h / scenarios.length;

  const scenBars = scenarios
    .map((s, i) => {
      const y = p3.y + i * rowH + 4;
      const bh = rowH - 8;
      const wMed = mapX3(s.medianSnr) - p3.x;
      const wP90 = mapX3(s.p90Snr) - p3.x;
      const col = s.probGt8 >= 20 ? "#22c55e" : s.probGt5 >= 15 ? "#f59e0b" : "#64748b";
      return `
        <text x="${p3.x - 10}" y="${(y + bh * 0.7).toFixed(1)}" text-anchor="end" fill="#e2e8f0" font-size="11.5">${esc(s.label)}</text>
        <rect x="${p3.x}" y="${y.toFixed(1)}" width="${wP90.toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="${col}" fill-opacity="0.30"/>
        <rect x="${p3.x}" y="${y.toFixed(1)}" width="${wMed.toFixed(1)}" height="${bh.toFixed(1)}" rx="3" fill="${col}" fill-opacity="0.90"/>
        <text x="${(p3.x + wP90 + 6).toFixed(1)}" y="${(y + bh * 0.7).toFixed(1)}" fill="#cbd5e1" font-size="11">med ${s.medianSnr.toFixed(2)}σ | p90 ${s.p90Snr.toFixed(2)}σ | P(>8σ)=${s.probGt8}%</text>
      `;
    })
    .join("\n");

  return `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="550" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="20" font-weight="700">Planet Nine Astrometric Microlensing Feasibility in Real ${esc(ctx.release)} Data</text>
  <text x="550" y="54" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="12.5">Field: RA=${ctx.center.ra}°, Dec=${ctx.center.dec}° (β=${ctx.fieldBetaDeg.toFixed(1)}°), ${Math.round(ctx.density).toLocaleString("en-US")} usable stars/deg², ${ctx.years.toFixed(2)} yr ${esc(ctx.release)} (simulated epochs)</text>

  <!-- Panel 1 -->
  <rect x="${p1.x}" y="${p1.y}" width="${p1.w}" height="${p1.h}" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="${p1.x + 12}" y="${p1.y + 20}" fill="#f1f5f9" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="600">Simulated ${ctx.years.toFixed(1)}-yr P9 Parallax Loops (6.2 M⊕, 460 AU)</text>
  <text x="${p1.x + 12}" y="${p1.y + 36}" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="11">Example trial SNR=${showcase.totalSnr.toFixed(2)}σ | dots = nudged ${esc(ctx.release)} stars (orange ≥2σ, yellow ≥1σ)</text>
  <path d="${pathD}" fill="none" stroke="#60a5fa" stroke-width="1.4" stroke-opacity="0.7"/>
  ${starDots}

  <!-- Panel 2 -->
  <rect x="${p2.x}" y="${p2.y}" width="${p2.w}" height="${p2.h}" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="${p2.x + 12}" y="${p2.y + 20}" fill="#f1f5f9" font-family="Segoe UI, Arial, sans-serif" font-size="13" font-weight="600">Real ${esc(ctx.release)} Per-Transit AL Precision (Log Scale, inferred)</text>
  <text x="${p2.x + 12}" y="${p2.y + 36}" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="11">Derived from ${ctx.nStars} real stars in ${ctx.density ? (ctx.nStars / ctx.density).toFixed(3) : "?"} deg² patch (median ${ctx.medTransits} transits)</text>
  ${bars2}

  <!-- Panel 3 -->
  <rect x="40" y="382" width="1020" height="332" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="56" y="404" fill="#f1f5f9" font-family="Segoe UI, Arial, sans-serif" font-size="13.5" font-weight="600">Coherent Matched-Filter SNR Across Scenarios (Solid = Median, Light = 90th Percentile, 200 MC Trials)</text>
  <line x1="${mapX3(5).toFixed(1)}" y1="${p3.y - 4}" x2="${mapX3(5).toFixed(1)}" y2="${p3.y + p3.h}" stroke="#f59e0b" stroke-dasharray="5,4" stroke-width="1.5"/>
  <text x="${mapX3(5).toFixed(1)}" y="${p3.y + p3.h + 14}" text-anchor="middle" fill="#f59e0b" font-family="Segoe UI, Arial, sans-serif" font-size="11">5σ (known orbit)</text>
  <line x1="${mapX3(8).toFixed(1)}" y1="${p3.y - 4}" x2="${mapX3(8).toFixed(1)}" y2="${p3.y + p3.h}" stroke="#ef4444" stroke-dasharray="5,4" stroke-width="1.5"/>
  <text x="${mapX3(8).toFixed(1)}" y="${p3.y + p3.h + 14}" text-anchor="middle" fill="#ef4444" font-family="Segoe UI, Arial, sans-serif" font-size="11">8σ (blind search threshold)</text>
  ${scenBars}
</svg>`;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
