// Vera C. Rubin Observatory (8.4m LSST) — HelioLinC-3D Orphan Orbit Linker (v6)
// Queries the public Fink LSST Broker API (https://api.lsst.fink-portal.org) for live 2026 Rubin 8.4m
// unlinked, uncataloged, single-night "orphan" alerts (is_sso=false, is_cataloged=false, nDiaSources<=2),
// transforms them into heliocentric 3D coordinates across D = 30..1000 AU (removing Earth's parallax loop!),
// links >= 3-4 distinct-night detections onto Keplerian KBO / Extreme TNO / NOX orbits (< 0.6" RMS),
// cross-matches IMCCE SkyBoT (MPC observatory code X05 = Vera C. Rubin), and embeds real 8.4m Rubin
// Science / Template / Difference cutouts from Fink /api/v1/cutouts into a forensic SVG board!
//
// Usage:
//   node rubin_nox_linker.mjs --ra=150.12 --dec=2.21 --radius=1800 --prefix=rubin_v6_cosmos [--self-test]
//     [--null-test [--null-only] [--seed=12345]]   time-scrambled false-alarm measurement (see runNullTest)

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;
const RAD_TO_ARCSEC = 206264.80624709636;
const DAYS_PER_YR = 365.25;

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
const FIELD_RA = CLI.ra !== undefined ? Number(CLI.ra) : 35.71;
const FIELD_DEC = CLI.dec !== undefined ? Number(CLI.dec) : -4.75;
const RADIUS_ARCSEC = CLI.radius ? Number(CLI.radius) : 1800; // 0.5 deg = 0.7854 deg^2 per cone!
const RINGS = CLI.rings !== undefined ? Number(CLI.rings) : 0; // 0=1 cone (0.79 deg²), 1=7 cones (~4.0 deg²), 2=19 cones (~9.6 deg²!)
const PREFIX = CLI.prefix || `rubin_v6_ra${FIELD_RA.toFixed(1).replace(".", "p")}`;
const OUT_DIR = path.resolve(CLI.out || path.join(__dirname, "results"));
const SELF_TEST = CLI.flags.has("self-test");
const DEEP_MODE = CLI.flags.has("deep");
const MIN_SNR = CLI["min-snr"] ? Number(CLI["min-snr"]) : (DEEP_MODE ? 4.5 : 5.5);
const MIN_REL = CLI["min-rel"] ? Number(CLI["min-rel"]) : (DEEP_MODE ? 0.50 : 0.65);
const MIN_NIGHTS = CLI["min-nights"] ? Number(CLI["min-nights"]) : (DEEP_MODE ? 4 : 3);
const NULL_TEST = CLI.flags.has("null-test") || CLI.flags.has("null-only");
const NULL_ONLY = CLI.flags.has("null-only");
const NULL_SEED = CLI.seed !== undefined ? Number(CLI.seed) : 12345;
const INCLUDE_SSO = CLI.flags.has("include-sso"); // Optional: include known SSOs for live KBO benchmark!
const GM_SUN_AU3_DAY2 = 2.959122082855911e-4; // Exact Gaussian gravitational constant k^2
fs.mkdirSync(OUT_DIR, { recursive: true });

// ======================== EARTH HELIOCENTRIC EPHEMERIS (ICRS / J2000) ========================
// Low-precision solar theory (~1e-4 AU). Fink RA/Dec are ICRS, so the solar longitude is referred to the
// J2000 equinox (remove general precession 1.3969713 deg/century) and the fixed J2000 obliquity is used.
export function earthHelioICRS(mjd) {
  const d = mjd - 51544.5; // days since J2000.0 (MJD 51544.5)
  const T = d / 36525;
  const g = (357.52911 + 0.9856002817 * d) * DEG;
  const q = (280.46646 + 0.98564736 * d) * DEG;
  const L = q + (1.914602 * Math.sin(g) + 0.019993 * Math.sin(2 * g) + 0.000289 * Math.sin(3 * g)) * DEG - 1.3969713 * T * DEG;
  const R = 1.000140612 - 0.016708617 * Math.cos(g) - 0.000139589 * Math.cos(2 * g);
  const eps = 23.4392911 * DEG;
  // Sun geocentric -> Earth heliocentric = -Sun!
  const xs = R * Math.cos(L);
  const ys = R * Math.sin(L) * Math.cos(eps);
  const zs = R * Math.sin(L) * Math.sin(eps);
  return [-xs, -ys, -zs];
}

// Rubin X05 (Cerro Pachon) WGS84 geodetic site -> geocentric vector in ICRS (AU), rotated by GMST.
const X05 = { lonDeg: -70.7494, latDeg: -30.2446, hKm: 2.647 };
const AU_KM = 149597870.7;
export function siteGeocentricICRS(mjdTai, site = X05) {
  const a = 6378.137, f = 1 / 298.257223563, e2 = f * (2 - f);
  const phi = site.latDeg * DEG;
  const N = a / Math.sqrt(1 - e2 * Math.sin(phi) ** 2);
  const rxy = (N + site.hKm) * Math.cos(phi);
  const z = (N * (1 - e2) + site.hKm) * Math.sin(phi);
  // ponytail: UT1 ~ UTC = TAI - 37 s (DUT1 < 0.9 s ignored); site vector precession/nutation from J2000
  // (~0.3 deg in RA by 2026 -> < 3e-7 AU) ignored.
  const jdUt = mjdTai - 37 / 86400 + 2400000.5;
  const gmst = (280.46061837 + 360.98564736629 * (jdUt - 2451545.0)) * DEG;
  const th = gmst + site.lonDeg * DEG;
  return [(rxy * Math.cos(th)) / AU_KM, (rxy * Math.sin(th)) / AU_KM, z / AU_KM];
}

// Topocentric observer (Rubin X05) heliocentric ICRS position (AU).
export function observerHelioICRS(mjd) {
  const e = earthHelioICRS(mjd), s = siteGeocentricICRS(mjd);
  return [e[0] + s[0], e[1] + s[1], e[2] + s[2]];
}

function skyToUnit(raDeg, decDeg) {
  const ra = raDeg * DEG, dec = decDeg * DEG;
  const cd = Math.cos(dec);
  return [cd * Math.cos(ra), cd * Math.sin(ra), Math.sin(dec)];
}

function unitToSky(x, y, z) {
  const r = Math.hypot(x, y, z);
  const dec = Math.asin(Math.max(-1, Math.min(1, z / r))) / DEG;
  const ra = ((Math.atan2(y, x) / DEG) % 360 + 360) % 360;
  return { ra, dec };
}

// Tangent plane basis around (ra0, dec0)
function buildTangentBasis(ra0Deg, dec0Deg) {
  const ra0 = ra0Deg * DEG, dec0 = dec0Deg * DEG;
  const c0 = [Math.cos(dec0) * Math.cos(ra0), Math.cos(dec0) * Math.sin(ra0), Math.sin(dec0)];
  const east = [-Math.sin(ra0), Math.cos(ra0), 0];
  const north = [-Math.sin(dec0) * Math.cos(ra0), -Math.sin(dec0) * Math.sin(ra0), Math.cos(dec0)];
  return { c0, east, north };
}

// Transform geocentric observation (ra, dec, mjd) -> heliocentric tangent plane (hx, hy) in arcsec at trial distance D!
function geoToHelioTangent(raDeg, decDeg, mjd, D, basis) {
  const u = skyToUnit(raDeg, decDeg);
  const e = observerHelioICRS(mjd);
  const edotu = e[0] * u[0] + e[1] * u[1] + e[2] * u[2];
  const e2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
  const disc = edotu * edotu + D * D - e2;
  if (disc <= 0) return null;
  const delta = -edotu + Math.sqrt(disc);
  const hx = (e[0] + delta * u[0]) / D;
  const hy = (e[1] + delta * u[1]) / D;
  const hz = (e[2] + delta * u[2]) / D;
  const denom = hx * basis.c0[0] + hy * basis.c0[1] + hz * basis.c0[2];
  if (denom <= 0.1) return null;
  const xi = ((hx * basis.east[0] + hy * basis.east[1] + hz * basis.east[2]) / denom) * RAD_TO_ARCSEC;
  const eta = ((hx * basis.north[0] + hy * basis.north[1] + hz * basis.north[2]) / denom) * RAD_TO_ARCSEC;
  return { x: xi, y: eta };
}

// Forward predict geocentric (ra, dec) at mjd from heliocentric tangent state (hx0, hy0, vx, vy, mjd0, D)!
function predictGeoSky(hx0, hy0, vx, vy, mjd0, D, mjd, basis) {
  const dt = mjd - mjd0;
  const xi = (hx0 + vx * dt) / RAD_TO_ARCSEC;
  const eta = (hy0 + vy * dt) / RAD_TO_ARCSEC;
  const rx = basis.c0[0] + xi * basis.east[0] + eta * basis.north[0];
  const ry = basis.c0[1] + xi * basis.east[1] + eta * basis.north[1];
  const rz = basis.c0[2] + xi * basis.east[2] + eta * basis.north[2];
  const rn = Math.hypot(rx, ry, rz);
  const Hx = (D * rx) / rn, Hy = (D * ry) / rn, Hz = (D * rz) / rn;
  const e = observerHelioICRS(mjd);
  return unitToSky(Hx - e[0], Hy - e[1], Hz - e[2]);
}

function skySepArcsec(ra1, dec1, ra2, dec2) {
  const cosD = Math.cos(((dec1 + dec2) * 0.5) * DEG);
  let dRa = ra1 - ra2;
  if (dRa > 180) dRa -= 360;
  if (dRa < -180) dRa += 360;
  return Math.hypot(dRa * cosD, dec1 - dec2) * 3600;
}

// ======================== FINK LSST PUBLIC API FETCHER (64-BIT ID SAFE!) ========================
async function fetchFinkConesearch(ra, dec, radiusArcsec) {
  const cols = [
    "r:diaObjectId", "r:diaSourceId", "r:ra", "r:dec", "r:midpointMjdTai", "r:band",
    "r:psfFlux", "r:psfFluxErr", "r:snr", "r:reliability", "r:extendedness",
    "r:templateFlux", "r:templateFluxErr", "r:nDiaSources",
    "r:firstDiaSourceMjdTai", "r:lastDiaSourceMjdTai",
    "r:isDipole", "r:isNegative", "r:pixelFlags_cr", "r:pixelFlags_saturated",
    "r:pixelFlags_streak", "r:pixelFlags_edge", "r:pixelFlags_bad",
    "r:pixelFlags_injected", "r:pixelFlags_injectedCenter",
    "f:is_sso", "f:is_cataloged", "f:xm_gaiadr3_DR3Name", "r:ssObjectId",
  ].join(",");

  const ac = new AbortController();
  const timer = setTimeout(() => ac.abort(), 45000);
  try {
    const r = await fetch("https://api.lsst.fink-portal.org/api/v1/conesearch", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ ra, dec, radius: radiusArcsec, columns: cols, "output-format": "json" }),
      signal: ac.signal,
    });
    if (!r.ok) throw new Error(`Fink API HTTP ${r.status}`);
    const rawTxt = await r.text();
    // Preserve exact 64-bit integer IDs as strings before JSON.parse!
    const safeTxt = rawTxt.replace(/("(?:r:diaObjectId|r:diaSourceId|r:ssObjectId)":\s*)(-?\d{15,})/g, '$1"$2"');
    return JSON.parse(safeTxt);
  } finally {
    clearTimeout(timer);
  }
}

async function fetchRubinCutoutBase64(diaSourceId, kind = "Science") {
  try {
    const ac = new AbortController();
    const timer = setTimeout(() => ac.abort(), 12000);
    const r = await fetch("https://api.lsst.fink-portal.org/api/v1/cutouts", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ diaSourceId: String(diaSourceId), kind, "output-format": "PNG" }),
      signal: ac.signal,
    });
    clearTimeout(timer);
    if (!r.ok) return null;
    const buf = Buffer.from(await r.arrayBuffer());
    if (buf.length < 100) return null;
    return "data:image/png;base64," + buf.toString("base64");
  } catch {
    return null;
  }
}

// Returns an array of objects (possibly empty = genuinely nothing known) or null on ANY failure
// (HTTP error, network/timeout, SkyBoT error flag, unparseable body). Retries once.
export async function querySkyBoTX05(ra, dec, mjd, srDeg = 0.03, retries = 1) {
  for (let att = 0; att <= retries; att++) {
    const res = await querySkyBoTX05Once(ra, dec, mjd, srDeg);
    if (res) return res;
    if (att < retries) await new Promise((r) => setTimeout(r, 500));
  }
  return null;
}

async function querySkyBoTX05Once(ra, dec, mjd, srDeg) {
  // ponytail: -ep is given in the TAI MJD scale as-is (SkyBoT expects UTC/TT; 37-69 s offset is < 0.01" for TNOs).
  const url = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep=${(mjd + 2400000.5).toFixed(5)}&-ra=${ra.toFixed(5)}&-dec=${dec.toFixed(5)}&-sr=${srDeg}&-mime=text&-output=basic&-loc=X05`;
  const ac = new AbortController();
  const timer = setTimeout(() => ac.abort(), 15000);
  try {
    const r = await fetch(url, { signal: ac.signal });
    if (!r.ok) return null;
    const txt = await r.text();
    // SkyBoT text header: "# Flag: N" with N=1 objects found, 0 none found, -1 error.
    const flagM = txt.match(/^#\s*Flag\s*:\s*(-?\d+)/im);
    if (!flagM || Number(flagM[1]) < 0) return null;
    if (Number(flagM[1]) === 0) return [];
    const objs = [];
    for (const line of txt.split(/\r?\n/)) {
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
        sepArcsec: Number(skySepArcsec(ra, dec, raDeg, decDeg).toFixed(2)),
        helioDistAU: Number(p[11]),
      });
    }
    if (objs.length === 0) return null; // Flag says objects found but none parsed -> unparseable
    objs.sort((a, b) => a.sepArcsec - b.sepArcsec);
    return objs;
  } catch {
    return null;
  } finally {
    clearTimeout(timer);
  }
}

// Cross-match every epoch of a track against SkyBoT. Any failed epoch query => UNVERIFIED_QUERY_FAILED.
export async function skybotVetTrack(c, query = querySkyBoTX05) {
  const epochMatches = [];
  let failedEpochs = 0;
  for (const ep of c.epochs) {
    const sb = await query(ep.ra, ep.dec, ep.mjd, 0.015);
    if (sb === null) { failedEpochs++; epochMatches.push(null); continue; }
    epochMatches.push(sb.find((o) => o.sepArcsec <= 12.0) || null);
  }
  const matchedHits = epochMatches.filter(Boolean);
  const uniqueNames = [...new Set(matchedHits.map((h) => h.name))];
  const hasOuterMatch = matchedHits.some((h) => /KBO|TNO|SDO|Centaur|Detached/i.test(h.objClass || "") || h.helioDistAU >= 15);
  const hasInnerMatch = matchedHits.some((h) => h.helioDistAU > 0 && h.helioDistAU < 10);
  const base = { match: matchedHits[0] || null, matchedEpochs: matchedHits.length, failedEpochs, epochMatches };
  if (failedEpochs > 0) return { status: "UNVERIFIED_QUERY_FAILED", ...base };
  if (hasOuterMatch && uniqueNames.length === 1 && matchedHits.length >= 2) return { status: "CONFIRMED_KNOWN_KBO", ...base };
  if (hasInnerMatch) return { status: "MBA_CROSS_LINK", ...base };
  if (matchedHits.length > 0) return { status: "KNOWN_MPC", ...base };
  return { status: "TRUE_UNKNOWN_CANDIDATE", ...base };
}

// ======================== ORPHAN FILTER & NIGHT DEDUPLICATION ========================
function filterCleanOrphans(rawAlerts) {
  const stats = {
    totalRaw: rawAlerts.length,
    dupSource: 0, ssoSkip: 0, catalogedSkip: 0, flagSkip: 0,
    stationaryMultiNightSkip: 0, lowSnrRelSkip: 0, templateStaticSkip: 0, kept: 0,
  };
  const seenSrc = new Set();
  const clean = [];

  for (const a of rawAlerts) {
    const sid = String(a["r:diaSourceId"] || "");
    if (!sid || seenSrc.has(sid)) { stats.dupSource++; continue; }
    seenSrc.add(sid);

    if (!INCLUDE_SSO && (a["f:is_sso"] === true || (a["r:ssObjectId"] && a["r:ssObjectId"] !== "0" && a["r:ssObjectId"] !== 0))) {
      stats.ssoSkip++; continue;
    }
    if (!INCLUDE_SSO && (a["f:is_cataloged"] === true || (a["f:xm_gaiadr3_DR3Name"] && a["f:xm_gaiadr3_DR3Name"] !== "Fail"))) {
      stats.catalogedSkip++; continue;
    }
    if (
      a["r:isDipole"] || a["r:isNegative"] ||
      a["r:pixelFlags_cr"] || a["r:pixelFlags_saturated"] || a["r:pixelFlags_streak"] ||
      a["r:pixelFlags_edge"] || a["r:pixelFlags_bad"] ||
      a["r:pixelFlags_injected"] || a["r:pixelFlags_injectedCenter"]
    ) {
      stats.flagSkip++; continue;
    }

    // Critical stationary-variable/AGN/SN filter:
    // Moving KBO/NOX cannot stay at the same diaObjectId across multiple nights (> 0.25 days)!
    const nDia = Number(a["r:nDiaSources"] ?? 1);
    const firstMjd = Number(a["r:firstDiaSourceMjdTai"] ?? a["r:midpointMjdTai"]);
    const lastMjd = Number(a["r:lastDiaSourceMjdTai"] ?? a["r:midpointMjdTai"]);
    if (nDia > 3 || (lastMjd - firstMjd) > 0.25) {
      stats.stationaryMultiNightSkip++; continue;
    }

    const flux = Number(a["r:psfFlux"]);
    const fluxErr = Number(a["r:psfFluxErr"]);
    const snr = Number.isFinite(Number(a["r:snr"])) ? Number(a["r:snr"]) : (fluxErr > 0 ? flux / fluxErr : 0);
    const rel = Number(a["r:reliability"] ?? 1);
    if (!Number.isFinite(flux) || flux <= 0 || snr < MIN_SNR || rel < MIN_REL) {
      stats.lowSnrRelSkip++; continue;
    }

    // Empty-sky check in 8.4m Rubin static template (rejects bright static galaxy/star residuals!)
    const tFlux = Number(a["r:templateFlux"] ?? 0);
    const tErr = Number(a["r:templateFluxErr"] ?? 0);
    const tplSnr = tErr > 0 ? Math.abs(tFlux / tErr) : 0;
    if (tplSnr > 10.0) {
      stats.templateStaticSkip++; continue;
    }

    const mjd = Number(a["r:midpointMjdTai"]);
    const ra = Number(a["r:ra"]), dec = Number(a["r:dec"]);
    if (!Number.isFinite(mjd) || !Number.isFinite(ra) || !Number.isFinite(dec)) continue;
    const mag = Number((31.4 - 2.5 * Math.log10(flux)).toFixed(2));
    clean.push({
      id: sid,
      objId: String(a["r:diaObjectId"] || ""),
      ra, dec, mjd,
      night: nightKey(mjd), // local-noon split at Cerro Pachon
      band: String(a["r:band"] || "?"),
      snr: Number(snr.toFixed(1)),
      rel: Number(rel.toFixed(3)),
      mag,
      tplSnr: Number(tplSnr.toFixed(1)),
      isSSO: Boolean(a["f:is_sso"]),
      synthetic: false,
    });
  }

  // Collapse same-night duplicate alerts within 3.5" (e.g. two visits 30 min apart) keeping highest-SNR epoch!
  clean.sort((a, b) => a.night - b.night || b.snr - a.snr);
  const dedup = [];
  const byNight = new Map();
  for (const pt of clean) {
    const arr = byNight.get(pt.night) || [];
    if (!arr.some((q) => skySepArcsec(pt.ra, pt.dec, q.ra, q.dec) < 3.5)) {
      arr.push(pt);
      byNight.set(pt.night, arr);
      dedup.push(pt);
    }
  }
  stats.kept = dedup.length;
  return { orphans: dedup, stats };
}

// ======================== HELIOLINC-3D ORBIT LINKER & KEPLERIAN REFINER (v6.2) ========================
function fitCartesianKepler(pts, D) {
  const mjd0 = pts[0].mjd;
  const cart = [];
  for (const p of pts) {
    const u = skyToUnit(p.ra, p.dec);
    const e = observerHelioICRS(p.mjd);
    const edotu = e[0] * u[0] + e[1] * u[1] + e[2] * u[2];
    const e2 = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
    const disc = edotu * edotu + D * D - e2;
    if (disc <= 0) return { rms: 999, D };
    const delta = -edotu + Math.sqrt(disc);
    cart.push({
      t: p.mjd - mjd0,
      mjd: p.mjd,
      ra: p.ra,
      dec: p.dec,
      P: [e[0] + delta * u[0], e[1] + delta * u[1], e[2] + delta * u[2]],
    });
  }
  const Pmid = cart[Math.floor(cart.length / 2)].P;
  const rMid = Math.hypot(Pmid[0], Pmid[1], Pmid[2]);
  const r3 = rMid * rMid * rMid;
  const acc = [-GM_SUN_AU3_DAY2 * Pmid[0] / r3, -GM_SUN_AU3_DAY2 * Pmid[1] / r3, -GM_SUN_AU3_DAY2 * Pmid[2] / r3];

  const n = cart.length;
  let st = 0, st2 = 0;
  const sP = [0, 0, 0], stP = [0, 0, 0];
  for (const c of cart) {
    st += c.t; st2 += c.t * c.t;
    for (let k = 0; k < 3; k++) {
      const pk = c.P[k] - 0.5 * acc[k] * c.t * c.t;
      sP[k] += pk;
      stP[k] += c.t * pk;
    }
  }
  const det = n * st2 - st * st;
  if (det < 1e-9) return { rms: 999, D };
  const P0 = [0, 0, 0], V0 = [0, 0, 0];
  for (let k = 0; k < 3; k++) {
    V0[k] = (n * stP[k] - st * sP[k]) / det;
    P0[k] = (sP[k] - V0[k] * st) / n;
  }

  const predictSky = (mjd) => {
    const dt = mjd - mjd0;
    const e = observerHelioICRS(mjd);
    const px = P0[0] + V0[0] * dt + 0.5 * acc[0] * dt * dt;
    const py = P0[1] + V0[1] * dt + 0.5 * acc[1] * dt * dt;
    const pz = P0[2] + V0[2] * dt + 0.5 * acc[2] * dt * dt;
    return unitToSky(px - e[0], py - e[1], pz - e[2]);
  };

  let s2 = 0;
  for (const c of cart) {
    const pred = predictSky(c.mjd);
    const err = skySepArcsec(c.ra, c.dec, pred.ra, pred.dec);
    s2 += err * err;
  }
  const rms = Math.sqrt(s2 / n);
  const vAuYr = Math.hypot(V0[0], V0[1], V0[2]) * DAYS_PER_YR;
  const vCirc = (2 * Math.PI) / Math.sqrt(D);
  return { rms, D, P0, V0, acc, mjd0, vAuYr, vRatio: vAuYr / vCirc, predictSky };
}

function refineOrbit3D(pts, initD, basis) {
  // Multi-scale grid refinement over D in [25 .. 1150 AU] with 2-body solar gravity!
  let best = fitCartesianKepler(pts, initD);
  for (let logD = Math.log(25); logD <= Math.log(1150); logD += 0.08) {
    const r = fitCartesianKepler(pts, Math.exp(logD));
    if (r.rms < best.rms && r.vRatio <= 1.55) best = r;
  }
  const d0 = best.D;
  for (let f = 0.85; f <= 1.15; f += 0.015) {
    const r = fitCartesianKepler(pts, d0 * f);
    if (r.rms < best.rms && r.vRatio <= 1.55) best = r;
  }
  return best;
}

// Automatically extend any vetted seed tracklet across ALL nights in the field using its exact 3D Keplerian ephemeris!
function extendTrackletAllNights(seedEpochs, fit, nightMap) {
  const usedNights = new Set(seedEpochs.map((e) => e.night));
  const mags = seedEpochs.map((e) => e.mag);
  const medMag = mags.sort((a, b) => a - b)[Math.floor(mags.length / 2)];
  const extended = [...seedEpochs];
  const minMjd = seedEpochs[0].mjd;
  const maxMjd = seedEpochs[seedEpochs.length - 1].mjd;
  // Extrapolation window scales safely with arc length & distance (longer arcs / slower distant orbits extrapolate cleanly!)
  const maxExtDays = Math.min(180, Math.max(25, (maxMjd - minMjd) * 2.5 + fit.D * 0.4));

  for (const [n, arr] of nightMap.entries()) {
    if (usedNights.has(n)) continue;
    const tSample = arr[0]?.mjd;
    if (!tSample) continue;
    if (tSample < minMjd - maxExtDays || tSample > maxMjd + maxExtDays) continue;
    const predApprox = fit.predictSky(tSample);
    let bestHit = null, bestSep = 3.5; // generous 3.5" catch for 20-40d extrapolation, then strictly refitted!
    for (const o of arr) {
      if (Math.abs(o.mag - medMag) > 1.3) continue;
      const pExact = fit.predictSky(o.mjd);
      const sep = skySepArcsec(o.ra, o.dec, pExact.ra, pExact.dec);
      if (sep < bestSep) { bestSep = sep; bestHit = o; }
    }
    if (bestHit) {
      const trial = [...extended, bestHit].sort((a, b) => a.mjd - b.mjd);
      const refit = refineOrbit3D(trial, fit.D);
      if (refit.rms <= 0.48 && refit.vRatio <= 1.48) {
        extended.push(bestHit);
        usedNights.add(n);
        fit = refit;
      }
    }
  }
  extended.sort((a, b) => a.mjd - b.mjd);
  return { epochs: extended, fit };
}

// A track touching ANY injected point is synthetic (a real+synthetic mix must never count as real).
export function isSyntheticTrack(epochs) {
  return epochs.some((x) => x.synthetic);
}

// Night label (integer, local-noon boundary at site longitude) for a TAI MJD.
export function nightKey(mjd, lonDeg = X05.lonDeg) {
  return Math.floor(mjd + lonDeg / 360 - 0.5);
}

// False-alarm measurement: identical linking on the same (real) alerts with whole nights' MJD labels
// permuted by a seeded RNG (within-night offsets preserved). Any surviving track is a false linkage.
export function timeScrambleOrphans(orphans, seed) {
  let st = seed >>> 0;
  const rnd = () => { st = (st + 0x6d2b79f5) >>> 0; let t = st; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
  const nights = [...new Set(orphans.map((o) => o.night))].sort((a, b) => a - b);
  const perm = [...nights];
  for (let i = perm.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [perm[i], perm[j]] = [perm[j], perm[i]]; }
  const map = new Map(nights.map((n, i) => [n, perm[i]]));
  return orphans.map((o) => ({ ...o, night: map.get(o.night), mjd: o.mjd + (map.get(o.night) - o.night) }));
}

function runNullTest(orphans, basis, seed) {
  const scrambled = timeScrambleOrphans(orphans.filter((o) => !o.synthetic), seed);
  const { candidates } = runHelioLinC3D(scrambled, basis);
  return { nTracks: candidates.length, seed };
}

function runHelioLinC3D(orphans, basis) {
  // Trial heliocentric distance shells covering KBOs (30-120 AU) and Extreme TNOs / NOX (130-1000 AU)
  const longMult = DEEP_MODE ? 1.75 : 1.0;
  const mn = MIN_NIGHTS;
  const distShells = [
    { D: 34, maxPairDays: Math.round(14 * longMult), maxLinkDays: Math.round(35 * longMult), minNights: mn, maxRms: 0.65, tolArcsec: 2.2 },
    { D: 45, maxPairDays: Math.round(16 * longMult), maxLinkDays: Math.round(42 * longMult), minNights: mn, maxRms: 0.60, tolArcsec: 2.0 },
    { D: 60, maxPairDays: Math.round(22 * longMult), maxLinkDays: Math.round(55 * longMult), minNights: mn, maxRms: 0.55, tolArcsec: 1.8 },
    { D: 82, maxPairDays: Math.round(28 * longMult), maxLinkDays: Math.round(65 * longMult), minNights: mn, maxRms: 0.55, tolArcsec: 1.6 },
    { D: 112, maxPairDays: Math.round(35 * longMult), maxLinkDays: Math.round(80 * longMult), minNights: mn, maxRms: 0.50, tolArcsec: 1.5 },
    { D: 160, maxPairDays: Math.round(45 * longMult), maxLinkDays: Math.round(105 * longMult), minNights: mn, maxRms: 0.45, tolArcsec: 1.4 },
    { D: 240, maxPairDays: Math.round(60 * longMult), maxLinkDays: Math.round(135 * longMult), minNights: mn, maxRms: 0.45, tolArcsec: 1.3 },
    { D: 360, maxPairDays: Math.round(75 * longMult), maxLinkDays: Math.round(170 * longMult), minNights: mn, maxRms: 0.45, tolArcsec: 1.2 },
    { D: 520, maxPairDays: Math.round(95 * longMult), maxLinkDays: Math.round(210 * longMult), minNights: mn, maxRms: 0.45, tolArcsec: 1.2 },
    { D: 760, maxPairDays: Math.round(115 * longMult), maxLinkDays: Math.round(250 * longMult), minNights: mn, maxRms: 0.45, tolArcsec: 1.2 },
    ...(DEEP_MODE ? [{ D: 980, maxPairDays: 160, maxLinkDays: 280, minNights: mn, maxRms: 0.45, tolArcsec: 1.2 }] : []),
  ];

  // Group orphans by distinct observing night
  const nightMap = new Map();
  for (const o of orphans) {
    if (!nightMap.has(o.night)) nightMap.set(o.night, []);
    nightMap.get(o.night).push(o);
  }
  const nights = [...nightMap.keys()].sort((a, b) => a - b);
  console.log(`   Running HelioLinC-3D across ${distShells.length} distance shells (34–760 AU) on ${orphans.length} clean orphans (${nights.length} distinct nights)...`);

  const rawTracklets = [];
  let pairsTested = 0;

  for (const sh of distShells) {
    const { D, maxPairDays, maxLinkDays, minNights, maxRms, tolArcsec } = sh;
    // Maximum heliocentric angular rate (arcsec/day) for bound Keplerian orbit (v <= 1.38 * v_circ)
    const maxRate = (1.38 * ((2 * Math.PI) / Math.sqrt(D)) / D) * (RAD_TO_ARCSEC / DAYS_PER_YR);
    const cellSize = Math.max(8, tolArcsec * 4);
    const pairCellSize = Math.max(35, (maxRate * maxPairDays) / 4);

    // Pre-transform every night's orphans to heliocentric tangent coordinates + dual spatial hash (fine 8" for 3rd-night lookup + coarse for 200x faster pair search)!
    const nightData = new Map();
    for (const n of nights) {
      const pts = [];
      const grid = new Map();
      const pairGrid = new Map();
      for (const o of nightMap.get(n)) {
        const h = geoToHelioTangent(o.ra, o.dec, o.mjd, D, basis);
        if (!h) continue;
        const item = { o, hx: h.x, hy: h.y };
        pts.push(item);
        const gx = Math.floor(h.x / cellSize), gy = Math.floor(h.y / cellSize);
        const key = `${gx},${gy}`;
        if (!grid.has(key)) grid.set(key, []);
        grid.get(key).push(item);
        const px = Math.floor(h.x / pairCellSize), py = Math.floor(h.y / pairCellSize);
        const pkey = `${px},${py}`;
        if (!pairGrid.has(pkey)) pairGrid.set(pkey, []);
        pairGrid.get(pkey).push(item);
      }
      nightData.set(n, { pts, grid, pairGrid });
    }

    const queryGrid = (grid, x, y, rad) => {
      const rCells = Math.ceil(rad / cellSize);
      const cx = Math.floor(x / cellSize), cy = Math.floor(y / cellSize);
      let best = null, bestD = rad;
      for (let dy = -rCells; dy <= rCells; dy++) {
        for (let dx = -rCells; dx <= rCells; dx++) {
          const bucket = grid.get(`${cx + dx},${cy + dy}`);
          if (!bucket) continue;
          for (const item of bucket) {
            const d = Math.hypot(item.hx - x, item.hy - y);
            if (d < bestD) { bestD = d; best = item; }
          }
        }
      }
      return best;
    };

    const seenKeys = new Set();

    for (let ni = 0; ni < nights.length; ni++) {
      const n1 = nights[ni];
      const d1 = nightData.get(n1);
      for (let nj = ni + 1; nj < nights.length; nj++) {
        const n2 = nights[nj];
        const dtN = n2 - n1;
        if (dtN < 1 || dtN > maxPairDays) continue;
        const d2 = nightData.get(n2);
        const maxSep = maxRate * dtN + 3.0;
        const rCellsPair = Math.ceil(maxSep / pairCellSize);

        for (const p1 of d1.pts) {
          // Query p2 candidates in coarse d2.pairGrid within maxSep (200x faster on deep fields)!
          const cx = Math.floor(p1.hx / pairCellSize), cy = Math.floor(p1.hy / pairCellSize);
          for (let dy = -rCellsPair; dy <= rCellsPair; dy++) {
            for (let dx = -rCellsPair; dx <= rCellsPair; dx++) {
              const bucket = d2.pairGrid.get(`${cx + dx},${cy + dy}`);
              if (!bucket) continue;
              for (const p2 of bucket) {
                const dt = p2.o.mjd - p1.o.mjd;
                if (dt < 0.65) continue;
                const hSep = Math.hypot(p2.hx - p1.hx, p2.hy - p1.hy);
                if (hSep > maxRate * dt + 2.5) continue;
                if (Math.abs(p2.o.mag - p1.o.mag) > 1.8) continue;
                pairsTested++;

                const vx = (p2.hx - p1.hx) / dt;
                const vy = (p2.hy - p1.hy) / dt;

                // Link all other nights along this exact heliocentric straight line!
                const linked = [p1.o, p2.o];
                for (let nk = 0; nk < nights.length; nk++) {
                  if (nk === ni || nk === nj) continue;
                  const n3 = nights[nk];
                  if (Math.abs(n3 - n1) > maxLinkDays && Math.abs(n3 - n2) > maxLinkDays) continue;
                  const d3 = nightData.get(n3);
                  if (d3.pts.length === 0) continue;
                  const t3 = d3.pts[0].o.mjd;
                  const predX = p1.hx + vx * (t3 - p1.o.mjd);
                  const predY = p1.hy + vy * (t3 - p1.o.mjd);
                  const hit = queryGrid(d3.grid, predX, predY, tolArcsec);
                  if (hit && Math.abs(hit.o.mag - p1.o.mag) <= 1.8) {
                    // Verify with exact mjd of hit!
                    const exX = p1.hx + vx * (hit.o.mjd - p1.o.mjd);
                    const exY = p1.hy + vy * (hit.o.mjd - p1.o.mjd);
                    if (Math.hypot(hit.hx - exX, hit.hy - exY) <= tolArcsec) {
                      linked.push(hit.o);
                    }
                  }
                }

                if (linked.length >= minNights) {
                  linked.sort((a, b) => a.mjd - b.mjd);
                  const key = linked.map((x) => x.id).join("|");
                  if (seenKeys.has(key)) continue;
                  seenKeys.add(key);

                  // Check geocentric total motion >= 3.0" (strictly non-stationary!)
                  const geoSpan = skySepArcsec(linked[0].ra, linked[0].dec, linked[linked.length - 1].ra, linked[linked.length - 1].dec);
                  if (geoSpan < 3.0) continue;

                  // Check photometric consistency (tight for 3-night linkages to reject accidental MBA cross-links!)
                  const mags = linked.map((x) => x.mag);
                  const meanMag = mags.reduce((a, b) => a + b, 0) / mags.length;
                  const magStd = Math.sqrt(mags.reduce((a, m) => a + (m - meanMag) ** 2, 0) / mags.length);
                  const maxAllowedMagStd = linked.length >= 4 ? 0.65 : 0.38;
                  if (magStd > maxAllowedMagStd) continue;

                  // Exact 3D Keplerian orbit refinement with 2-body solar gravity!
                  const seedFit = refineOrbit3D(linked, D, basis);
                  const seedAllowedRms = linked.length >= 4 ? 0.50 : (DEEP_MODE ? 0.10 : 0.12);
                  const seedAllowedVRatio = linked.length >= 4 ? 1.45 : 1.35;
                  const meanSnrSeed = linked.reduce((a, x) => a + x.snr, 0) / linked.length;
                  if (seedFit.rms <= seedAllowedRms && seedFit.vRatio <= seedAllowedVRatio && (!DEEP_MODE || linked.length >= 4 || meanSnrSeed >= 5.2)) {
                    // Auto-extend across ALL remaining nights in the field (e.g. merges split 14-day arcs into full-season 5-15n orbits!)
                    const ext = extendTrackletAllNights(linked, seedFit, nightMap);
                    const finalEpochs = ext.epochs;
                    const fit = ext.fit;
                    const fMags = finalEpochs.map((x) => x.mag);
                    const fMeanMag = fMags.reduce((a, b) => a + b, 0) / fMags.length;
                    const fMagStd = Math.sqrt(fMags.reduce((a, m) => a + (m - fMeanMag) ** 2, 0) / fMags.length);
                    const fGeoSpan = skySepArcsec(finalEpochs[0].ra, finalEpochs[0].dec, finalEpochs[finalEpochs.length - 1].ra, finalEpochs[finalEpochs.length - 1].dec);
                    rawTracklets.push({
                      nNights: finalEpochs.length,
                      spanDays: Number((finalEpochs[finalEpochs.length - 1].mjd - finalEpochs[0].mjd).toFixed(2)),
                      geoMotionArcsec: Number(fGeoSpan.toFixed(2)),
                      distAU: Number(fit.D.toFixed(1)),
                      vAuYr: Number(fit.vAuYr.toFixed(3)),
                      vRatio: Number(fit.vRatio.toFixed(2)),
                      rmsArcsec: Number(fit.rms.toFixed(3)),
                      meanMag: Number(fMeanMag.toFixed(2)),
                      magStd: Number(fMagStd.toFixed(2)),
                      raRef: Number(finalEpochs[0].ra.toFixed(6)),
                      decRef: Number(finalEpochs[0].dec.toFixed(6)),
                      mjdRef: Number(finalEpochs[0].mjd.toFixed(6)),
                      synthetic: isSyntheticTrack(finalEpochs),
                      epochs: finalEpochs,
                    });
                  }
                }
              }
            }
          }
        }
      }
    }
  }

  // Deduplicate overlapping tracklets (prefer more nights, then lower RMS!)
  rawTracklets.sort((a, b) => b.nNights - a.nNights || a.rmsArcsec - b.rmsArcsec);
  const kept = [];
  for (const tr of rawTracklets) {
    const ids = new Set(tr.epochs.map((e) => e.id));
    const dup = kept.some((k) => {
      const shared = k.epochs.filter((e) => ids.has(e.id)).length;
      return shared >= 2;
    });
    if (!dup) kept.push(tr);
  }
  return { candidates: kept, pairsTested };
}

// ======================== FORENSIC SVG DASHBOARD WITH REAL 8.4m RUBIN CUTOUTS ========================
function generateRubinSVG(report, outSvg) {
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");
  const cands = report.candidates.slice(0, 8);
  const W = 1120;
  const H = 260 + Math.max(1, cands.length) * 165;

  const cards = cands.map((c, idx) => {
    const y0 = 180 + idx * 165;
    const isKnown = c.skybot?.status === "CONFIRMED_KNOWN_KBO" || c.skybot?.status === "KNOWN_MPC";
    const col = c.synthetic ? "#c084fc" : (isKnown ? "#38bdf8" : (c.skybot?.status === "TRUE_UNKNOWN_CANDIDATE" ? "#22c55e" : "#f59e0b"));
    const st = c.skybot?.status;
    const badge = c.synthetic ? "SYNTHETIC NOX RECOVERED" : (isKnown ? `★ KBO: ${c.skybot.match.name}`
      : st === "TRUE_UNKNOWN_CANDIDATE" ? `UNKNOWN ${c.distAU >= 130 ? "eTNO/NOX" : "KBO"} CANDIDATE`
        : st === "UNVERIFIED_QUERY_FAILED" ? "UNVERIFIED (SkyBoT FAILED)" : "NOT VETTED");

    const stamps = c.epochs.slice(0, 5).map((ep, ei) => {
      const x = 28 + ei * 212;
      const dStr = new Date((ep.mjd - 40587) * 86400000 - 37000).toISOString().slice(5, 16).replace("T", " "); // TAI -> UTC
      const sciImg = ep.cutoutSci ? `<image x="${x}" y="${y0 + 46}" width="62" height="62" href="${ep.cutoutSci}"/>` : `<rect x="${x}" y="${y0 + 46}" width="62" height="62" fill="#020617" stroke="#334155"/><text x="${x+31}" y="${y0+80}" text-anchor="middle" fill="#64748b" font-size="8">Sci</text>`;
      const tplImg = ep.cutoutTpl ? `<image x="${x + 66}" y="${y0 + 46}" width="62" height="62" href="${ep.cutoutTpl}"/>` : `<rect x="${x + 66}" y="${y0 + 46}" width="62" height="62" fill="#020617" stroke="#334155"/><text x="${x+97}" y="${y0+80}" text-anchor="middle" fill="#64748b" font-size="8">Tpl</text>`;
      const difImg = ep.cutoutDif ? `<image x="${x + 132}" y="${y0 + 46}" width="62" height="62" href="${ep.cutoutDif}"/>` : `<rect x="${x + 132}" y="${y0 + 46}" width="62" height="62" fill="#020617" stroke="#334155"/><text x="${x+163}" y="${y0+80}" text-anchor="middle" fill="#64748b" font-size="8">Diff</text>`;
      return `
        <text x="${x + 97}" y="${y0 + 41}" text-anchor="middle" fill="#cbd5e1" font-size="9.5">${esc(dStr)} | ${ep.band}=${ep.mag}m (${ep.snr}σ)</text>
        ${sciImg}${tplImg}${difImg}
        <text x="${x + 97}" y="${y0 + 122}" text-anchor="middle" fill="#94a3b8" font-size="8.5">Sci | Tpl | Diff (tpl ${ep.tplSnr}σ)</text>
      `;
    }).join("");

    return `
      <rect x="18" y="${y0}" width="${W - 36}" height="150" rx="8" fill="#1e293b" stroke="#334155"/>
      <text x="30" y="${y0 + 21}" fill="#f8fafc" font-size="13" font-weight="700">#${idx + 1} | D ~ ${c.distAU} AU | ${c.nNights} nights (${c.spanDays}d) | RMS = ${c.rmsArcsec}" | mag = ${c.meanMag} (±${c.magStd}) | motion = ${c.geoMotionArcsec}" | v/v_circ = ${c.vRatio}</text>
      <rect x="${W - 260}" y="${y0 + 7}" width="232" height="20" rx="4" fill="${col}" fill-opacity="0.18" stroke="${col}"/>
      <text x="${W - 144}" y="${y0 + 21}" text-anchor="middle" fill="${col}" font-size="10.5" font-weight="700">${esc(badge)}</text>
      ${stamps}
    `;
  }).join("\n");

  const emptyMsg = cands.length === 0
    ? `<rect x="18" y="180" width="${W - 36}" height="65" rx="8" fill="#1e293b" stroke="#22c55e"/><text x="${W / 2}" y="218" text-anchor="middle" fill="#22c55e" font-size="14" font-weight="700">Clean Null — 0 unlinked 3+ night KBO / NOX orphan orbits found across ${report.stats.areaDeg2} deg² of 8.4m Rubin data!</text>`
    : "";

  const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial" font-size="20" font-weight="700">Vera C. Rubin Observatory (8.4m LSST) — HelioLinC-3D NOX &amp; KBO Orphan Linker</text>
  <text x="${W / 2}" y="56" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial" font-size="12">Field: RA=${report.field.ra}°, Dec=${report.field.dec >= 0 ? "+" : ""}${report.field.dec}° (r=${(report.field.radiusArcsec/60).toFixed(1)}' = ${report.stats.areaDeg2} deg²) | Live Fink LSST 2026 Alerts + SkyBoT (X05)</text>
  <rect x="18" y="76" width="${W - 36}" height="82" rx="8" fill="#1e293b" stroke="#334155"/>
  <text x="36" y="102" fill="#38bdf8" font-size="13" font-weight="700">Raw Rubin Alerts: ${report.stats.totalRaw.toLocaleString()}  |  Clean Orphans: ${report.stats.kept.toLocaleString()} (${report.stats.distinctNights} nights)  |  3D Pairs Tested: ${report.stats.pairsTested.toLocaleString()}  |  Linked Candidates: ${report.candidates.length}</text>
  <text x="36" y="126" fill="#94a3b8" font-size="11">Rejected before linking: stationary/var/SN=${report.stats.stationaryMultiNightSkip}, cataloged/Gaia=${report.stats.catalogedSkip}, known SSO=${report.stats.ssoSkip}, template static=${report.stats.templateStaticSkip}, flags/dipole/injected=${report.stats.flagSkip}, low SNR/rel=${report.stats.lowSnrRelSkip}</text>
  <text x="36" y="146" fill="#cbd5e1" font-size="11">Updated: ${esc(report.generatedAt.slice(0, 19).replace("T", " "))} UTC | Runtime: ${report.stats.runtimeSec}s | FAR: ${report.nullTest ? `${report.nullTest.nTracks} null tracks (seed ${report.nullTest.seed})` : "not measured"}</text>
  ${cards}
  ${emptyMsg}
</svg>`;
  fs.writeFileSync(outSvg, svg);
}

// Build hexagonal multi-cone tiling for wide-field Rubin sweeps (spacing = 1.62 * radius for seamless overlap!)
function buildHexCones(ra0, dec0, radiusArcsec, rings) {
  const cones = [{ ra: ra0, dec: dec0 }];
  if (rings <= 0) return cones;
  const stepDeg = (radiusArcsec / 3600) * 1.62;
  const cosD0 = Math.cos(dec0 * DEG);
  for (let q = -rings; q <= rings; q++) {
    for (let r = -rings; r <= rings; r++) {
      if (q === 0 && r === 0) continue;
      if (Math.abs(q + r) > rings) continue;
      const dxDeg = stepDeg * (q + r * 0.5);
      const dyDeg = stepDeg * (r * Math.sqrt(3) / 2);
      const dec = dec0 + dyDeg;
      const ra = ((ra0 + dxDeg / Math.max(0.15, Math.cos(dec * DEG))) % 360 + 360) % 360;
      cones.push({ ra: Number(ra.toFixed(4)), dec: Number(dec.toFixed(4)) });
    }
  }
  return cones;
}

// ======================== MAIN ========================
async function main() {
  const t0 = Date.now();
  const cones = buildHexCones(FIELD_RA, FIELD_DEC, RADIUS_ARCSEC, RINGS);
  // True non-overlapping effective sky area of hexagonal mosaic (each hex cell covers 0.866 * step^2, outer ring adds edge cap)
  const coneArea = Math.PI * ((RADIUS_ARCSEC / 3600) ** 2);
  const stepDeg = (RADIUS_ARCSEC / 3600) * 1.62;
  const areaDeg2 = RINGS === 0
    ? Number(coneArea.toFixed(4))
    : Number(((cones.length - 1) * 0.866 * stepDeg * stepDeg + coneArea).toFixed(3));
  console.log(`=== VERA C. RUBIN 8.4m (LSST) — HELIOLINC-3D ORPHAN LINKER (${DEEP_MODE ? "v6.2 Deep Long-Arc" : "v6.2 Wide-Field"}) ===`);
  console.log(`Field: RA=${FIELD_RA}°, Dec=${FIELD_DEC >= 0 ? "+" : ""}${FIELD_DEC}° | rings=${RINGS} (${cones.length} hex cones, ~${areaDeg2} deg²) | minSNR=${MIN_SNR} | minRel=${MIN_REL}${DEEP_MODE ? " | DEEP=ON (2-body Kepler + 60-160d + Auto-Extend)" : ""}`);

  console.log(`1) Fetching live 2026 Vera Rubin alerts across ${cones.length} cone(s) from Fink LSST API...`);
  const raw = [];
  let activeCones = 0;
  for (let i = 0; i < cones.length; i += 4) {
    const batch = cones.slice(i, i + 4);
    const res = await Promise.all(
      batch.map(async (cn, idx) => {
        for (let att = 1; att <= 2; att++) {
          try {
            const arr = await fetchFinkConesearch(cn.ra, cn.dec, RADIUS_ARCSEC);
            if (!Array.isArray(arr)) throw new Error("unexpected Fink response");
            console.log(`   Cone ${i + idx + 1}/${cones.length} (${cn.ra}, ${cn.dec}): ${arr.length.toLocaleString()} alerts`);
            return arr; // empty array = successfully searched, nothing there (still covered area)
          } catch (e) {
            if (att === 2) { console.log(`   Cone ${i + idx + 1}/${cones.length} failed: ${e.message}`); return null; }
            await new Promise((r) => setTimeout(r, 1500));
          }
        }
        return null;
      })
    );
    for (const arr of res) {
      if (arr) { activeCones++; raw.push(...arr); }
    }
  }
  // ponytail: partial mosaics scale the tiled area by the succeeded-cone fraction (edge-vs-interior cone weight ignored).
  const effectiveAreaDeg2 = Number(((areaDeg2 * activeCones) / cones.length).toFixed(4));
  const { orphans, stats } = filterCleanOrphans(raw);
  const nights = [...new Set(orphans.map((o) => o.night))].sort((a, b) => a - b);
  console.log(`   Active cones: ${activeCones}/${cones.length} (~${effectiveAreaDeg2} deg²) | Raw alerts: ${stats.totalRaw.toLocaleString()} -> Clean orphans: ${orphans.length.toLocaleString()} across ${nights.length} nights!`);
  console.log(`   Filtered out: stationary=${stats.stationaryMultiNightSkip}, cataloged=${stats.catalogedSkip}, sso=${stats.ssoSkip}, tplStatic=${stats.templateStaticSkip}, flags=${stats.flagSkip}, lowSNR=${stats.lowSnrRelSkip}`);

  const basis = buildTangentBasis(FIELD_RA, FIELD_DEC);

  if (SELF_TEST && nights.length >= 4) {
    console.log("\n[SELF-TEST] Injecting synthetic 48 AU KBO (r=23.2) and 480 AU NOX (r=23.6) across real Rubin 2026 observing nights...");
    // Pick 4 real observing nights from this field's actual cadence!
    const kboNights = nights.slice(0, Math.min(nights.length, 6)).filter((n, idx) => idx === 0 || n - nights[0] <= 25).slice(0, 4);
    const noxNights = nights.filter((n, idx) => idx === 0 || n - nights[0] <= 120).filter((_, i, a) => i === 0 || i === Math.floor(a.length / 3) || i === Math.floor((2 * a.length) / 3) || i === a.length - 1).slice(0, 4);

    const injectOrbit = (useNights, tag, D, vx, vy, mag) => {
      if (useNights.length < 3) return;
      const mjd0 = orphans.find((o) => o.night === useNights[0]).mjd;
      for (let i = 0; i < useNights.length; i++) {
        const refMjd = orphans.find((o) => o.night === useNights[i]).mjd;
        const sky = predictGeoSky(120, -80, vx, vy, mjd0, D, refMjd, basis);
        // Add realistic 0.08" Rubin astrometric jitter!
        const jRa = sky.ra + ((Math.sin(i * 17.3) * 0.06) / 3600);
        const jDec = sky.dec + ((Math.cos(i * 29.1) * 0.06) / 3600);
        orphans.push({
          id: `SYNTH_${tag}_${i}`, objId: `SYNTH_${tag}_${i}`,
          ra: jRa, dec: jDec, mjd: refMjd, night: useNights[i],
          band: "r", snr: 12.5, rel: 0.99, mag: mag + Number((Math.sin(i * 5) * 0.08).toFixed(2)),
          tplSnr: 0.2, isSSO: false, synthetic: true,
        });
      }
      console.log(`   [SELF-TEST] Injected ${tag}: D=${D} AU, nights=${useNights.length} (span=${(useNights[useNights.length-1]-useNights[0])}d), mag=${mag}`);
    };
    injectOrbit(kboNights, "KBO48", 48, -6.2, 1.8, 23.2);
    injectOrbit(noxNights, "NOX480", 480, 0.14, 0.05, 23.6);
  }

  let nullTest = null;
  if (NULL_TEST) {
    console.log(`\n[NULL-TEST] Re-linking time-scrambled alerts (seed=${NULL_SEED})...`);
    nullTest = runNullTest(orphans, basis, NULL_SEED);
    console.log(`   [NULL-TEST] Surviving tracks on scrambled epochs: ${nullTest.nTracks}`);
    if (NULL_ONLY) {
      const outNull = path.join(OUT_DIR, `${PREFIX}${SELF_TEST ? "_selftest" : ""}_nulltest.json`);
      fs.writeFileSync(outNull, JSON.stringify({ prefix: PREFIX, generatedAt: new Date().toISOString(), field: { ra: FIELD_RA, dec: FIELD_DEC, radiusArcsec: RADIUS_ARCSEC, rings: RINGS }, nullTest }, null, 2));
      console.log(`   ${outNull}`);
      return;
    }
  }

  console.log("\n2) Running HelioLinC-3D Keplerian Orphan Linker (34–760 AU)...");
  const { candidates, pairsTested } = runHelioLinC3D(orphans, basis);
  console.log(`   Pairs tested: ${pairsTested.toLocaleString()} -> ${candidates.length} vetted multi-night 3D candidates!`);

  // Cross-match EVERY epoch of top 25 candidates against SkyBoT (X05 = Vera C. Rubin) & fetch real 8.4m Rubin PNG cutouts!
  for (let i = 0; i < Math.min(25, candidates.length); i++) {
    const c = candidates[i];
    if (c.synthetic) {
      c.skybot = { status: "SYNTHETIC_INJECTION", match: null, epochMatches: [] };
    } else {
      c.skybot = await skybotVetTrack(c);

      // Fetch real 8.4m Vera Rubin cutouts for CONFIRMED_KNOWN_KBO & TRUE_UNKNOWN_CANDIDATE!
      if (c.skybot.status !== "MBA_CROSS_LINK") {
        for (const ep of c.epochs.slice(0, 5)) {
          const [sci, tpl, dif] = await Promise.all([
            fetchRubinCutoutBase64(ep.id, "Science"),
            fetchRubinCutoutBase64(ep.id, "Template"),
            fetchRubinCutoutBase64(ep.id, "Difference"),
          ]);
          ep.cutoutSci = sci;
          ep.cutoutTpl = tpl;
          ep.cutoutDif = dif;
        }
      }
    }
    const tag = c.synthetic
      ? "[SYNTHETIC]"
      : c.skybot.status === "CONFIRMED_KNOWN_KBO"
        ? `[★ KNOWN KBO: ${c.skybot.match.name} (${c.skybot.matchedEpochs}/${c.nNights}n, ${c.skybot.match.helioDistAU?.toFixed(1)} AU, sep=${c.skybot.match.sepArcsec}")]`
        : c.skybot.status === "MBA_CROSS_LINK"
          ? `[MBA_CROSS: ${c.skybot.match.name} (${c.skybot.match.objClass})]`
          : c.skybot.status === "UNVERIFIED_QUERY_FAILED"
            ? `[UNVERIFIED: SkyBoT query failed on ${c.skybot.failedEpochs}/${c.nNights} epochs]`
            : `[${c.skybot.status}]`;
    console.log(`   #${i + 1} ${tag} | D~${c.distAU} AU | ${c.nNights}n (${c.spanDays}d) | RMS=${c.rmsArcsec}" | motion=${c.geoMotionArcsec}" | mag=${c.meanMag}(±${c.magStd}) | RA=${c.raRef}, Dec=${c.decRef}`);
  }

  // Keep only non-MBA-crosslink candidates for the forensic SVG board (all kept in JSON for audit!)
  const cleanCands = candidates.filter((c) => c.skybot?.status !== "MBA_CROSS_LINK");
  const runtimeSec = Number(((Date.now() - t0) / 1000).toFixed(1));
  const report = {
    prefix: PREFIX,
    survey: "Vera_Rubin_LSST_v6.1",
    observatoryCode: "X05",
    generatedAt: new Date().toISOString(),
    selfTest: SELF_TEST,
    nullTest,
    field: { ra: FIELD_RA, dec: FIELD_DEC, radiusArcsec: RADIUS_ARCSEC, rings: RINGS, conesQueried: cones.length, activeCones },
    stats: { ...stats, areaDeg2: effectiveAreaDeg2, distinctNights: nights.length, pairsTested, runtimeSec, cleanCandidatesCount: cleanCands.length },
    candidates: candidates.map((c) => ({
      ...c,
      epochs: c.epochs.map(({ cutoutSci, cutoutTpl, cutoutDif, ...rest }) => rest),
    })),
  };

  // Self-test runs contain injected tracks: never write them under the real-result file names.
  const fileTag = SELF_TEST ? "_selftest" : "";
  const outJson = path.join(OUT_DIR, `${PREFIX}${fileTag}_rubin_catalog.json`);
  const outSvg = path.join(OUT_DIR, `${PREFIX}${fileTag}_rubin_board.svg`);
  fs.writeFileSync(outJson, JSON.stringify(report, null, 2));
  generateRubinSVG({ ...report, candidates: cleanCands }, outSvg);
  console.log(`\n=== RUBIN v6.1 COMPLETE in ${runtimeSec}s (${effectiveAreaDeg2} deg²)! Clean KBO/NOX candidates: ${cleanCands.length} (total raw: ${candidates.length}) ===\n  ${outJson}\n  ${outSvg}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  main().catch((e) => { console.error("FATAL:", e); process.exit(1); });
}
