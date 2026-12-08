#!/usr/bin/env node
// Reusable Postage-Stamp Follow-Up & Forensic Vetting CLI Tool
// Downloads tiny Pan-STARRS1 single-epoch FITS cutouts (default 44x44 px = 11"x11") along each candidate's
// predicted trajectory (3D parallax orbit OR linear sky rate) + static background stack, computes exact
// difference stamps and a coherent shift-and-stack image, and renders an SVG Forensic Board for visual &
// quantitative inspection.
//
// Usage examples:
//   node followup_stamps.mjs --help
//   node followup_stamps.mjs --catalog=results/mosaic_catalog.json --pick="2010 VT164,2015 RU325,85.0945:23.3170,85.0535:23.2681,85.0972:23.2727"
//   node followup_stamps.mjs --catalog=results/mosaic_catalog.json --top=5 --unknown-only
//   node followup_stamps.mjs --targets=my_targets.json --out=results/my_followup.svg
//   node followup_stamps.mjs --ra=85.05348 --dec=23.26813 --mjd=55900.385 --dist=70 --name="Cand_70AU"

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;
const AU_PER_YR_SQ_GM = 4 * Math.PI * Math.PI;
const DAYS_PER_YR = 365.25;

function printHelp() {
  console.log(`
followup_stamps.mjs — Reusable Pan-STARRS1 Postage-Stamp Follow-Up Tool

INPUT MODES (choose one):
  1) From a scanner catalog JSON (mosaic_catalog.json or wild_scan_*.json):
     --catalog=<path>          Path to catalog JSON file
     --pick=<list>             Comma-separated selectors: SkyBoT name (e.g. "2010 VT164"),
                               label (e.g. "UNK:70AU"), or "RA:Dec" (matches within 15")
     --top=<N>                 Take top N detections sorted by LOO SNR (default: 5 if no --pick)
     --unknown-only            Only include detections not matched to SkyBoT/MPC
     --scans=<list>            Filter by scan type (e.g. "SCAN_B_KBO,SCAN_C_EXTREME_TNO_P9")

  2) From a custom JSON file containing an array of target objects:
     --targets=<path>          JSON array of { name, ra, dec, mjdRef, distAU?, vEastAuYr?,
                               vNorthAuYr?, vRaArcsecHr?, vDecArcsecHr?, tileId? }

  3) Ad-hoc single target via CLI flags:
     --ra=<deg> --dec=<deg> --mjd=<mjd> [--dist=<AU> | --vra=<"/h> --vdec=<"/h>] [--name=<label>]

OPTIONS:
  --survey=<ps1|decam>         Survey archive to query (default: auto-detect from manifest, else ps1)
  --size=<px>                  Cutout size in 0.25" pixels (default: 44 = 11" x 11")
  --window=<days>              Half-window in days when auto-querying warps (default: 14)
  --out=<path>                 Output SVG forensic board (default: results/followup_stamps.svg)
  --json=<path>                Output JSON measurements (default: results/followup_stamps.json)
  --help                       Show this help message
`);
}

function parseCLI() {
  const args = { flags: new Set() };
  for (const a of process.argv.slice(2)) {
    if (a === "--help" || a === "-h") args.flags.add("help");
    else if (a === "--unknown-only") args.flags.add("unknownOnly");
    else if (a === "--all-nights") args.flags.add("allNights");
    else {
      const m = a.match(/^--([^=]+)=(.*)$/);
      if (m) args[m[1]] = m[2];
    }
  }
  return args;
}

// ======================== FITS & 3D ORBIT MATH ========================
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
  if (header.BITPIX === -32 && nx > 0 && ny > 0) {
    for (let i = 0; i < nx * ny; i++) data[i] = buf.readFloatBE(offset + i * 4);
  }
  return { header, nx, ny, data };
}

// Earth heliocentric position in ICRS/J2000 (AU): solar longitude referred to the J2000 equinox
// (general precession 1.3969713 deg/century removed) with the fixed J2000 obliquity, matching ICRS RA/Dec.
// ponytail: geocentric (no topocentric site offset) - the observatory is only known per run (PS1 F51 / DECam W84),
// not stored per epoch; the site parallax (<0.3" at >=30 AU) largely cancels between t0 and t.
export function earthHeliocentricEQ(mjd) {
  const d = (mjd + 2400000.5) - 2451545.0;
  const T = d / 36525;
  const g = (357.5291092 + 0.98560028 * d) * DEG;
  const q = (280.459 + 0.98564736 * d) * DEG;
  const Lsun = q + (1.915 * Math.sin(g) + 0.020 * Math.sin(2 * g)) * DEG - 1.3969713 * T * DEG;
  const R = 1.00014 - 0.01671 * Math.cos(g) - 0.00014 * Math.cos(2 * g);
  const eps = 23.4392911 * DEG;
  return [-R * Math.cos(Lsun), -R * Math.cos(eps) * Math.sin(Lsun), -R * Math.sin(eps) * Math.sin(Lsun)];
}

// Site longitudes (deg East) for the local-noon night boundary.
export const SITE_LON = { ps1: -156.2575, decam: -70.8150, rubin: -70.7494 };
// Integer night label: nights split at local noon, not UTC midnight (which falls mid-night in Chile).
export function nightKey(mjd, lonDeg) {
  return Math.floor(mjd + lonDeg / 360 - 0.5);
}

function predictTargetPosition(target, mjd) {
  const mjd0 = target.mjdRef ?? target.mjd;
  if (target.vRaArcsecHr != null && target.vDecArcsecHr != null) {
    const dtHr = (mjd - mjd0) * 24;
    const cosD = Math.cos(target.dec * DEG);
    return {
      ra: target.ra + (target.vRaArcsecHr * dtHr) / (3600 * cosD),
      dec: target.dec + (target.vDecArcsecHr * dtHr) / 3600,
    };
  }
  const D0 = target.distAU || 100;
  const vE = target.vEastAuYr || 0;
  const vN = target.vNorthAuYr || 0;
  const dtYr = (mjd - mjd0) / DAYS_PER_YR;
  const E0 = earthHeliocentricEQ(mjd0);
  const Et = earthHeliocentricEQ(mjd);
  const a = target.ra * DEG, d = target.dec * DEG;
  const u = [Math.cos(d) * Math.cos(a), Math.cos(d) * Math.sin(a), Math.sin(d)];
  const eEast = [-Math.sin(a), Math.cos(a), 0];
  const eNorth = [-Math.sin(d) * Math.cos(a), -Math.sin(d) * Math.sin(a), Math.cos(d)];
  const r0 = [E0[0] + D0 * u[0], E0[1] + D0 * u[1], E0[2] + D0 * u[2]];
  const r0Mag = Math.hypot(r0[0], r0[1], r0[2]);
  const grav = -0.5 * (AU_PER_YR_SQ_GM / (r0Mag * r0Mag * r0Mag)) * dtYr * dtYr;
  const rt = [
    r0[0] + (vE * eEast[0] + vN * eNorth[0]) * dtYr + grav * r0[0],
    r0[1] + (vE * eEast[1] + vN * eNorth[1]) * dtYr + grav * r0[1],
    r0[2] + (vE * eEast[2] + vN * eNorth[2]) * dtYr + grav * r0[2],
  ];
  const dx = rt[0] - Et[0], dy = rt[1] - Et[1], dz = rt[2] - Et[2];
  const dist = Math.hypot(dx, dy, dz);
  return {
    ra: ((Math.atan2(dy, dx) / DEG) % 360 + 360) % 360,
    dec: Math.asin(Math.max(-1, Math.min(1, dz / dist))) / DEG,
  };
}

function robustStats(arr) {
  const vals = [];
  for (let i = 0; i < arr.length; i++) if (Number.isFinite(arr[i])) vals.push(arr[i]);
  if (vals.length < 10) return { median: 0, sigma: 1, validFrac: vals.length / Math.max(1, arr.length) };
  vals.sort((a, b) => a - b);
  const med = vals[Math.floor(vals.length / 2)];
  const dev = vals.map((v) => Math.abs(v - med)).sort((a, b) => a - b);
  return { median: med, sigma: Math.max(1e-9, 1.4826 * dev[Math.floor(dev.length / 2)]), validFrac: vals.length / arr.length };
}

// ======================== PAN-STARRS1 CUTOUT FETCHER ========================
async function queryPS1(ra, dec, filters = "r,i", type = "warp") {
  const url = `https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&filters=${filters}&type=${type}`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`PS1 list HTTP ${res.status}`);
  const lines = (await res.text()).trim().split(/\r?\n/).filter((l) => l.trim().length > 0);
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

async function fetchPS1Fits(filename, ra, dec, sizePx) {
  const url = `https://ps1images.stsci.edu/cgi-bin/fitscut.cgi?red=${encodeURIComponent(filename)}&ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&size=${sizePx}&format=fits`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`fitscut HTTP ${res.status}`);
  return parseFITSBuffer(Buffer.from(await res.arrayBuffer()));
}

// ======================== DECAM 4M (NOIRLAB NSC DR2) CUTOUT + TPV REPROJECTION ========================
async function queryDECamNSC(ra, dec, sizeDeg = 0.012) {
  const url = `https://datalab.noirlab.edu/sia/nsc_dr2?POS=${ra.toFixed(6)},${dec.toFixed(6)}&SIZE=${sizeDeg}&FORMAT=image/fits`;
  const res = await fetch(url);
  if (!res.ok) throw new Error(`DECam NSC DR2 SIA HTTP ${res.status}`);
  const txt = await res.text();
  const fields = [...txt.matchAll(/<FIELD[^>]*name="([^"]+)"/g)].map((m) => m[1]);
  const rows = [...txt.matchAll(/<TR>([\s\S]*?)<\/TR>/g)].map((m) =>
    [...m[1].matchAll(/<TD>([\s\S]*?)<\/TD>/g)].map((td) => td[1].replace(/&amp;/g, "&").trim())
  );
  const idx = (n) => fields.indexOf(n);
  return rows
    .filter((r) => (r[idx("proctype")] || "").toLowerCase().includes("instcal") && (r[idx("prodtype")] || "image").toLowerCase() === "image")
    .map((r) => {
      const d = r[idx("date_obs")];
      const mjd = d ? new Date(d.endsWith("Z") ? d : d + "Z").getTime() / 86400000 + 40587 : NaN;
      const b = (r[idx("obs_bandpass")] || "").trim().split(/\s+/)[0];
      return {
        mjd,
        filter: b.toLowerCase() === "vr" ? "VR" : b.toLowerCase(),
        exptime: Number(r[idx("exptime")] || 0),
        url: r[idx("access_url")],
      };
    })
    .filter((x) => Number.isFinite(x.mjd) && x.exptime >= 30 && /^(VR|r|i|z|g)$/.test(x.filter))
    .sort((a, b) => a.mjd - b.mjd);
}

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
    const r = Math.hypot(u, v), u2 = u * u, v2 = v * v, uv = u * v;
    const xi = p1[0] + p1[1] * u + p1[2] * v + p1[3] * r + p1[4] * u2 + p1[5] * uv + p1[6] * v2 + p1[7] * u2 * u + p1[8] * u2 * v + p1[9] * u * v2 + p1[10] * v2 * v;
    const eta = p2[0] + p2[1] * v + p2[2] * u + p2[3] * r + p2[4] * v2 + p2[5] * uv + p2[6] * u2 + p2[7] * v2 * v + p2[8] * v2 * u + p2[9] * v * u2 + p2[10] * u2 * u;
    return [xi, eta];
  };
  return (raDeg, decDeg) => {
    const ra0 = crval1 * DEG, dec0 = crval2 * DEG, ra = raDeg * DEG, dec = decDeg * DEG;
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
        const j11 = (fu - f0) / h, j12 = (fv - f0) / h, j21 = (gu - g0) / h, j22 = (gv - g0) / h;
        const jDet = j11 * j22 - j12 * j21;
        if (Math.abs(jDet) < 1e-18) break;
        u -= (j22 * df - j12 * dg) / jDet;
        v -= (-j21 * df + j11 * dg) / jDet;
      }
    }
    return { x: crpix1 + (cd22 * u - cd12 * v) / det - 1, y: crpix2 + (-cd21 * u + cd11 * v) / det - 1 };
  };
}

function reprojectStampNorthUp(srcFits, ra0Deg, dec0Deg, sizePx) {
  const skyToPx = buildTPV(srcFits.header);
  const cdelt = 0.25 / 3600;
  const ra0 = ra0Deg * DEG, dec0 = dec0Deg * DEG;
  const out = new Float32Array(sizePx * sizePx);
  const { nx: snx, ny: sny, data: sdata } = srcFits;
  for (let y = 0; y < sizePx; y++) {
    const eta = (y - (sizePx - 1) / 2) * cdelt * DEG;
    for (let x = 0; x < sizePx; x++) {
      const xi = -(x - (sizePx - 1) / 2) * cdelt * DEG;
      const denom = Math.cos(dec0) - eta * Math.sin(dec0);
      const ra = ((ra0 + Math.atan2(xi, denom)) / DEG % 360 + 360) % 360;
      const dec = Math.atan2(Math.sin(dec0) + eta * Math.cos(dec0), Math.hypot(xi, denom)) / DEG;
      const sp = skyToPx(ra, dec);
      const x0 = Math.floor(sp.x), y0 = Math.floor(sp.y);
      if (x0 < 0 || y0 < 0 || x0 + 1 >= snx || y0 + 1 >= sny) { out[y * sizePx + x] = NaN; continue; }
      const u = sp.x - x0, v = sp.y - y0;
      const a = sdata[y0 * snx + x0], b = sdata[y0 * snx + x0 + 1];
      const c = sdata[(y0 + 1) * snx + x0], d = sdata[(y0 + 1) * snx + x0 + 1];
      out[y * sizePx + x] = (Number.isFinite(a) && Number.isFinite(b) && Number.isFinite(c) && Number.isFinite(d))
        ? (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * c + u * d)
        : NaN;
    }
  }
  return { header: srcFits.header, nx: sizePx, ny: sizePx, data: out };
}

async function fetchDECamStamp(baseUrl, ra, dec, sizePx) {
  const sizeDeg = ((sizePx * 0.25 * 1.45) / 3600).toFixed(5);
  const url = baseUrl.replace(/POS=[^&]+/i, `POS=${ra.toFixed(6)},${dec.toFixed(6)}`).replace(/SIZE=[^&]+/i, `SIZE=${sizeDeg},${sizeDeg}`);
  const res = await fetch(url);
  if (!res.ok) throw new Error(`DECam cutout HTTP ${res.status}`);
  const raw = parseFITSBuffer(Buffer.from(await res.arrayBuffer()));
  return reprojectStampNorthUp(raw, ra, dec, sizePx);
}

async function fetchLegacyDR10Stamp(ra, dec, sizePx, filter) {
  const fetchBand = async (band) => {
    const url = `https://www.legacysurvey.org/viewer/cutout.fits?ra=${ra.toFixed(6)}&dec=${dec.toFixed(6)}&size=${sizePx}&layer=ls-dr10&pixscale=0.25&bands=${band}`;
    try {
      const res = await fetch(url);
      if (!res.ok) return null;
      const fits = parseFITSBuffer(Buffer.from(await res.arrayBuffer()));
      if (fits.nx !== sizePx || fits.ny !== sizePx) return null;
      let ok = 0;
      for (let i = 0; i < fits.data.length; i++) {
        if (!Number.isFinite(fits.data[i]) || fits.data[i] === 0) fits.data[i] = NaN;
        else ok++;
      }
      return ok / (sizePx * sizePx) >= 0.7 ? fits : null;
    } catch {
      return null;
    }
  };
  if (filter === "VR") {
    const [gF, rF] = await Promise.all([fetchBand("g"), fetchBand("r")]);
    if (!rF && !gF) return null;
    if (rF && !gF) return rF;
    if (gF && !rF) return gF;
    const blend = new Float32Array(sizePx * sizePx);
    for (let i = 0; i < blend.length; i++) {
      blend[i] = (Number.isFinite(gF.data[i]) && Number.isFinite(rF.data[i])) ? 0.4 * gF.data[i] + 0.6 * rF.data[i] : rF.data[i];
    }
    return { header: rF.header, nx: sizePx, ny: sizePx, data: blend };
  }
  if (!/^(g|r|i|z)$/.test(filter)) return null;
  return fetchBand(filter);
}

// ======================== TARGET SELECTION ========================
function loadTargetsFromCLI(cli) {
  if (cli.targets) {
    const raw = JSON.parse(fs.readFileSync(path.resolve(cli.targets), "utf8"));
    return Array.isArray(raw) ? raw : raw.targets || [];
  }
  if (cli.ra && cli.dec && cli.mjd) {
    return [{
      name: cli.name || `Target_${cli.ra}_${cli.dec}`,
      ra: Number(cli.ra),
      dec: Number(cli.dec),
      mjdRef: Number(cli.mjd),
      distAU: cli.dist ? Number(cli.dist) : undefined,
      vRaArcsecHr: cli.vra ? Number(cli.vra) : undefined,
      vDecArcsecHr: cli.vdec ? Number(cli.vdec) : undefined,
      scan: cli.vra ? "SCAN_A_FAST" : "SCAN_B_KBO",
    }];
  }
  if (cli.catalog) {
    const cat = JSON.parse(fs.readFileSync(path.resolve(cli.catalog), "utf8"));
    let list = cat.blindDetections
      ? cat.blindDetections
      : [
          ...(cat.detections?.scanA_fast || []),
          ...(cat.detections?.scanB_kbo || []),
          ...(cat.detections?.scanC_extreme_p9 || []),
        ];

    if (cli.scans) {
      const allowed = new Set(cli.scans.split(",").map((s) => s.trim()));
      list = list.filter((d) => allowed.has(d.scan));
    }
    if (cli.flags.has("unknownOnly")) {
      list = list.filter((d) => d.skybot?.status !== "KNOWN_MPC");
    }

    if (cli.pick) {
      const selectors = cli.pick.split(",").map((s) => s.trim()).filter(Boolean);
      const picked = [];
      for (const sel of selectors) {
        let match = null;
        if (sel.includes(":")) {
          const [raS, decS] = sel.split(":").map(Number);
          const cosD = Math.cos(decS * DEG);
          let bestSep = 20; // arcsec
          for (const d of list) {
            const sep = Math.hypot((d.ra - raS) * cosD * 3600, (d.dec - decS) * 3600);
            if (sep < bestSep) { bestSep = sep; match = d; }
          }
        } else {
          // Match by SkyBoT name or label (prefer highest LOO SNR)
          const matches = list.filter(
            (d) =>
              (d.skybot?.match?.name && d.skybot.match.name.toLowerCase() === sel.toLowerCase()) ||
              (d.label && d.label.toLowerCase() === sel.toLowerCase())
          );
          matches.sort((a, b) => (b.looSnr || 0) - (a.looSnr || 0));
          match = matches[0] || null;
        }
        if (match) {
          picked.push({
            ...match,
            name: match.skybot?.status === "KNOWN_MPC"
              ? `KNOWN: ${match.skybot.match.name}`
              : `${match.label || match.scan} (${match.tileId || "field"})`,
          });
        } else {
          console.warn(`Warning: selector "${sel}" matched no candidate in ${cli.catalog}`);
        }
      }
      return picked;
    }

    // Default: deduplicated top N by LOO SNR
    const topN = cli.top ? Number(cli.top) : 5;
    const sorted = [...list].sort((a, b) => (b.looSnr || 0) - (a.looSnr || 0));
    const unique = [];
    for (const d of sorted) {
      const cosD = Math.cos(d.dec * DEG);
      if (!unique.some((u) => Math.hypot((u.ra - d.ra) * cosD * 3600, (u.dec - d.dec) * 3600) < 25)) {
        unique.push({
          ...d,
          name: d.skybot?.status === "KNOWN_MPC"
            ? `KNOWN: ${d.skybot.match.name}`
            : `${d.label || d.scan} (${d.tileId || "field"})`,
        });
        if (unique.length >= topN) break;
      }
    }
    return unique;
  }
  return [];
}

// ======================== IMAGE DIFFERENCING & DIAGNOSTIC SCORING ========================
function diffAndScoreStamp(warpFits, stackFits) {
  const { nx, ny, data: w } = warpFits;
  const sw = robustStats(w);
  if (sw.validFrac < 0.5) return { valid: false, snr: null, zStamp: null };

  const diff = new Float32Array(nx * ny);
  if (stackFits && stackFits.data.length === nx * ny) {
    const s = stackFits.data;
    const ss = robustStats(s);
    let alpha = (warpFits.header.EXPTIME || 40) / (stackFits.header.EXPTIME || 1200);
    // For Legacy Survey DR10 (nanomaggies, ZP=22.5) or mismatched exposures, fit alpha from bright stars or MAGZERO!
    const ratios = [];
    for (let i = 0; i < nx * ny; i++) {
      if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) continue;
      const sv = s[i] - ss.median, wv = w[i] - sw.median;
      if (sv > 8 * ss.sigma && wv > 5 * sw.sigma) ratios.push(wv / sv);
    }
    if (ratios.length >= 12) {
      ratios.sort((a, b) => a - b);
      alpha = ratios[Math.floor(ratios.length / 2)];
    } else if (String(stackFits.header.SURVEY || "").includes("LegacySurvey") && Number.isFinite(warpFits.header.MAGZERO)) {
      alpha = Math.pow(10, (warpFits.header.MAGZERO - 22.5) / 2.5);
    }
    for (let i = 0; i < nx * ny; i++) {
      if (!Number.isFinite(w[i]) || !Number.isFinite(s[i])) { diff[i] = NaN; continue; }
      diff[i] = (w[i] - sw.median) - alpha * (s[i] - ss.median);
    }
  } else {
    for (let i = 0; i < nx * ny; i++) diff[i] = Number.isFinite(w[i]) ? w[i] - sw.median : NaN;
  }

  // Measure background noise strictly in outer ring (r > 6 px from center) so a bright object doesn't inflate sigma!
  const cx = (nx - 1) / 2, cy = (ny - 1) / 2;
  const bg = [];
  for (let y = 0; y < ny; y++) {
    for (let x = 0; x < nx; x++) {
      if (Math.hypot(x - cx, y - cy) >= 6 && Number.isFinite(diff[y * nx + x])) bg.push(diff[y * nx + x]);
    }
  }
  const sbg = robustStats(bg);
  const zStamp = new Float32Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) {
    zStamp[i] = Number.isFinite(diff[i]) ? (diff[i] - sbg.median) / sbg.sigma : NaN;
  }

  // Gaussian PSF matched-filter SNR at center (best of +-2 px = 25 offsets), calibrated against the
  // empirical null: same filter (single position + best-of-25) at off-source positions in this stamp.
  const best = bestOf25(zStamp, nx, ny, Math.round(cx), Math.round(cy));
  const nul = mfNull(zStamp, nx, ny);
  const snr = Number.isFinite(best.v) ? (best.v - nul.median) / nul.sigma : -Infinity;
  return {
    valid: true, snr: Number(snr.toFixed(2)), peakDx: best.dx, peakDy: best.dy, zStamp, rawSigma: sbg.sigma,
    mfSigma: Number(nul.sigma.toFixed(3)), nullThr: Number(nul.thr.toFixed(2)), nullN: nul.n,
  };
}

// Raw Gaussian matched-filter output (sum z*g / sqrt(sum g^2)) at integer pixel (x0, y0); NaN if too little coverage.
export function mfAt(z, nx, ny, x0, y0) {
  let acc = 0, w2 = 0;
  for (let dy = -5; dy <= 5; dy++) {
    for (let dx = -5; dx <= 5; dx++) {
      const xx = x0 + dx, yy = y0 + dy;
      if (xx < 0 || xx >= nx || yy < 0 || yy >= ny) continue;
      const v = z[yy * nx + xx];
      if (!Number.isFinite(v)) continue;
      const g = Math.exp(-0.5 * (dx * dx + dy * dy) / (1.9 * 1.9));
      acc += v * g;
      w2 += g * g;
    }
  }
  return w2 > 1.5 ? acc / Math.sqrt(w2) : NaN;
}

function bestOf25(z, nx, ny, x0, y0) {
  let v = -Infinity, dx = 0, dy = 0;
  for (let dy0 = -2; dy0 <= 2; dy0++) {
    for (let dx0 = -2; dx0 <= 2; dx0++) {
      const m = mfAt(z, nx, ny, x0 + dx0, y0 + dy0);
      if (m > v) { v = m; dx = dx0; dy = dy0; }
    }
  }
  return { v, dx, dy };
}

// Empirical matched-filter null from off-source positions (>= 14 px from center, filter fully inside the stamp):
// sigma of the single-position output (captures correlated noise, unlike the independent-pixel sqrt(w2) scaling)
// and the 99th percentile of the best-of-25 statistic in those sigma units (look-elsewhere-corrected threshold).
// ponytail: off-source positions are a fixed 2-px grid (overlapping, so not fully independent samples); if the
// stamp is too small (< 10 positions) it falls back to sigma=1 (independent-pixel assumption) and thr=2.5.
export function mfNull(z, nx, ny) {
  const cx = (nx - 1) / 2, cy = (ny - 1) / 2;
  const single = [], bests = [];
  for (let y = 7; y <= ny - 8; y += 2) {
    for (let x = 7; x <= nx - 8; x += 2) {
      if (Math.hypot(x - cx, y - cy) < 14) continue;
      const m = mfAt(z, nx, ny, x, y);
      if (!Number.isFinite(m)) continue;
      single.push(m);
      bests.push(bestOf25(z, nx, ny, x, y).v);
    }
  }
  if (single.length < 10) return { median: 0, sigma: 1, thr: 2.5, n: single.length };
  const st = robustStats(single);
  const nb = bests.map((b) => (b - st.median) / st.sigma).sort((a, b) => a - b);
  return { median: st.median, sigma: st.sigma, thr: nb[Math.min(nb.length - 1, Math.floor(0.99 * nb.length))], n: single.length };
}

function stackStamps(stamps, nx, ny) {
  const out = new Float32Array(nx * ny);
  for (let i = 0; i < nx * ny; i++) {
    const vals = [];
    for (const st of stamps) {
      if (st.valid && st.zStamp && Number.isFinite(st.zStamp[i])) vals.push(st.zStamp[i]);
    }
    if (vals.length === 0) { out[i] = NaN; continue; }
    // Robust sigma-clipped mean
    vals.sort((a, b) => a - b);
    const med = vals[Math.floor(vals.length / 2)];
    const kept = vals.filter((v) => Math.abs(v - med) <= 4.5 || vals.length <= 3);
    out[i] = kept.reduce((a, b) => a + b, 0) / Math.sqrt(kept.length);
  }
  return out;
}

// Compute automatic forensic verdict from stack stamp + individual frames + static sky check
export function evaluateVerdict(target, epochResults, stackedZ, staticStackFits, nx, ny) {
  const valid = epochResults.filter((e) => e.valid && e.snr != null);
  const cx = (nx - 1) / 2, cy = (ny - 1) / 2;

  // Measure center PSF SNR on the combined shift-and-stack stamp (fixed center, no offset search),
  // normalised by the empirical off-source matched-filter noise of the stack (correlated-noise correction).
  let minAnn = Infinity, maxBg = -Infinity;
  const cRaw = mfAt(stackedZ, nx, ny, Math.round(cx), Math.round(cy));
  const stackNull = mfNull(stackedZ, nx, ny);
  const combinedSnr = Number.isFinite(cRaw) ? (cRaw - stackNull.median) / stackNull.sigma : 0;

  // Check outer background max, annulus min, and 1D diffraction-spike/streak morphology on stackedZ
  for (let y = 3; y < ny - 3; y++) {
    for (let x = 3; x < nx - 3; x++) {
      const r = Math.hypot(x - cx, y - cy);
      const v = stackedZ[y * nx + x];
      if (!Number.isFinite(v)) continue;
      if (r >= 3.5 && r <= 7 && v < minAnn) minAnn = v;
      if (r >= 9 && v > maxBg) maxBg = v;
    }
  }

  // Smooth stackedZ with sigma=1.6 px for rotation-invariant 1D streak / elongation detection
  const sm = new Float32Array(nx * ny);
  for (let y = 3; y < ny - 3; y++) {
    for (let x = 3; x < nx - 3; x++) {
      let sA = 0, sW = 0;
      for (let dy = -3; dy <= 3; dy++) {
        for (let dx = -3; dx <= 3; dx++) {
          const v = stackedZ[(y + dy) * nx + (x + dx)];
          if (!Number.isFinite(v)) continue;
          const g = Math.exp(-0.5 * (dx * dx + dy * dy) / (1.6 * 1.6));
          sA += v * g; sW += g * g;
        }
      }
      sm[y * nx + x] = sW > 0.5 ? sA / Math.sqrt(sW) : NaN;
    }
  }
  const cPeak = Math.max(1e-3, sm[Math.round(cy) * nx + Math.round(cx)] || combinedSnr);
  let maxSymRidge = 0, maxRidgeContrast = 0;
  for (let aIdx = 0; aIdx < 12; aIdx++) {
    const th = (aIdx * Math.PI) / 12;
    const ct = Math.cos(th), st = Math.sin(th);
    const getSm = (r) => {
      const ix = Math.round(cx + r * ct), iy = Math.round(cy + r * st);
      return (ix >= 3 && ix < nx - 3 && iy >= 3 && iy < ny - 3) ? sm[iy * nx + ix] : NaN;
    };
    const getPerp = (r) => {
      const ix = Math.round(cx - r * st), iy = Math.round(cy + r * ct);
      return (ix >= 3 && ix < nx - 3 && iy >= 3 && iy < ny - 3) ? sm[iy * nx + ix] : NaN;
    };
    const pVals = [6, 8, 10].map(getSm).filter(Number.isFinite);
    const nVals = [-6, -8, -10].map(getSm).filter(Number.isFinite);
    const perpVals = [-10, -8, -6, 6, 8, 10].map(getPerp).filter(Number.isFinite);
    const posMean = pVals.length ? pVals.reduce((a, b) => a + b, 0) / pVals.length : 0;
    const negMean = nVals.length ? nVals.reduce((a, b) => a + b, 0) / nVals.length : 0;
    const perpMean = perpVals.length ? perpVals.reduce((a, b) => a + b, 0) / perpVals.length : 0;
    const symRidge = Math.min(posMean, negMean) / cPeak;
    if (symRidge > maxSymRidge) maxSymRidge = symRidge;
    const asymRidge = Math.max(posMean, negMean) / cPeak;
    const contrast = ((posMean + negMean) * 0.5 - perpMean) / cPeak;
    if (asymRidge > 0.42 && contrast > maxRidgeContrast) maxRidgeContrast = contrast;
  }

  // 2D second-central-moment axis ratio inside r <= 8 px
  let wSum = 0, mx = 0, my = 0;
  const threshM = Math.max(1.8, 0.22 * cPeak);
  for (let dy = -8; dy <= 8; dy++) {
    for (let dx = -8; dx <= 8; dx++) {
      if (dx * dx + dy * dy > 64) continue;
      const v = sm[(Math.round(cy) + dy) * nx + (Math.round(cx) + dx)];
      if (Number.isFinite(v) && v > threshM) { wSum += v; mx += v * dx; my += v * dy; }
    }
  }
  let axisRatio = 1.0;
  if (wSum > 0) {
    mx /= wSum; my /= wSum;
    let ixx = 0, iyy = 0, ixy = 0;
    for (let dy = -8; dy <= 8; dy++) {
      for (let dx = -8; dx <= 8; dx++) {
        if (dx * dx + dy * dy > 64) continue;
        const v = sm[(Math.round(cy) + dy) * nx + (Math.round(cx) + dx)];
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
    axisRatio = Math.sqrt(Math.max(0.25, 0.5 * (tr + disc)) / Math.max(0.25, 0.5 * (tr - disc)));
  }

  // Check if a stationary bright star sits right at center of ANY epoch's static reference stack (not just Night 1!)
  let staticCenterSnr = 0;
  if (staticStackFits) {
    const s = staticStackFits.data;
    const ss = robustStats(s);
    const cVal = s[Math.round(cy) * nx + Math.round(cx)];
    if (Number.isFinite(cVal)) staticCenterSnr = (cVal - ss.median) / ss.sigma;
  }
  const maxEpochStaticSnr = Math.max(staticCenterSnr, ...valid.map((e) => e.staticSnr ?? -99));

  // An epoch is a detection only above the best-of-25 null threshold measured in its own stamp (min 2.5).
  const isPos = (e) => e.snr >= Math.max(2.5, e.nullThr ?? 2.5);
  const posEpochs = valid.filter(isPos).length;
  const lon = target.siteLonDeg ?? SITE_LON.ps1;
  const distinctPosNights = new Set(valid.filter(isPos).map((e) => nightKey(e.mjd, lon))).size;
  const isFast = target.scan === "SCAN_A_FAST" || target.vRaArcsecHr != null;
  const isScanC = target.scan === "SCAN_C_EXTREME_TNO_P9" || (target.distAU != null && target.distAU >= 130);

  let verdict = "LIKELY_NOISE_OR_ARTIFACT";
  let color = "#ef4444";
  let note = "Weak or inconsistent across epochs";

  const isKnownTarget = /^(KNOWN_|CONFIRMED_KNOWN)/.test(target.skybot?.status || "");
  if (isKnownTarget && posEpochs >= 2 && combinedSnr >= 5.5) {
    verdict = `CONFIRMED_KNOWN (${target.skybot.match?.name})`;
    color = "#22c55e";
    note = `Ground-truth benchmark recovered | ${posEpochs}/${valid.length} epochs above null threshold, stack ${combinedSnr.toFixed(1)}σ`;
  } else if (isKnownTarget) {
    verdict = `KNOWN_NOT_RECOVERED (${target.skybot.match?.name})`;
    color = "#f59e0b";
    note = `Known object NOT detected (${posEpochs}/${valid.length} epochs above null threshold, stack ${combinedSnr.toFixed(1)}σ)`;
  } else if (maxSymRidge > 0.25 || maxRidgeContrast > 0.28 || axisRatio > 2.4) {
    verdict = "DIFFRACTION_SPIKE_OR_STREAK";
    color = "#ef4444";
    note = `Linear 1D streak/spike (ridge=${maxSymRidge.toFixed(2)}, axisRatio=${axisRatio.toFixed(2)})`;
  } else if (maxEpochStaticSnr > 9.0) {
    verdict = "STATIC_GALAXY_OR_STAR";
    color = "#f59e0b";
    note = `Permanent static source (${maxEpochStaticSnr.toFixed(0)}σ) in deep reference stack`;
  } else if (isScanC && distinctPosNights < 3 && combinedSnr >= 7.5 && posEpochs >= Math.max(3, Math.ceil(valid.length * 0.65))) {
    verdict = "NEEDS_3RD_NIGHT_CONFIRM";
    color = "#f59e0b";
    note = `2-night linkage only (${posEpochs}/${valid.length} epochs, ${distinctPosNights} nights) — needs 3rd night`;
  } else if (combinedSnr >= 7.5 && posEpochs >= Math.max(3, Math.ceil(valid.length * 0.65)) && (isFast || distinctPosNights >= 2)) {
    verdict = "STRONG_REAL_CANDIDATE";
    color = "#22c55e";
    note = `Clean moving PSF across ${posEpochs}/${valid.length} epochs (${distinctPosNights} nights)`;
  } else if (combinedSnr >= 5.5 && posEpochs >= 2) {
    verdict = "MARGINAL_FOLLOWUP";
    color = "#f59e0b";
    note = `Borderline (${posEpochs}/${valid.length} epochs above null threshold, ${distinctPosNights} nights) — needs deeper check`;
  }

  return {
    verdict,
    color,
    note,
    combinedSnr: Number(combinedSnr.toFixed(2)),
    staticCenterSnr: Number(staticCenterSnr.toFixed(1)),
    maxEpochStaticSnr: Number(maxEpochStaticSnr.toFixed(1)),
    maxSymRidge: Number(maxSymRidge.toFixed(2)),
    axisRatio: Number(axisRatio.toFixed(2)),
    posEpochs,
    totalValidEpochs: valid.length,
    distinctPosNights,
  };
}

// ======================== COMPACT EMBEDDED BMP STAMP RENDERER ========================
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

function arrayToBmpDataUri(data, nx, ny, vmin, vmax) {
  const rowStride = Math.ceil((nx * 3) / 4) * 4;
  const imgSize = rowStride * ny;
  const buf = Buffer.alloc(54 + imgSize);
  buf.write("BM", 0);
  buf.writeUInt32LE(54 + imgSize, 2);
  buf.writeUInt32LE(54, 10);
  buf.writeUInt32LE(40, 14);
  buf.writeInt32LE(nx, 18);
  buf.writeInt32LE(ny, 22); // bottom-up: row 0 = South, top = North
  buf.writeUInt16LE(1, 26);
  buf.writeUInt16LE(24, 28);
  buf.writeUInt32LE(imgSize, 34);
  for (let row = 0; row < ny; row++) {
    for (let col = 0; col < nx; col++) {
      const [r, g, b] = heatRGB(data[row * nx + col], vmin, vmax);
      const off = 54 + row * rowStride + col * 3;
      buf[off] = b; buf[off + 1] = g; buf[off + 2] = r;
    }
  }
  return "data:image/bmp;base64," + buf.toString("base64");
}

function generateForensicSVG(results, sizePx) {
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;");
  const maxCols = Math.max(4, ...results.map((r) => Math.min(6, r.epochs.length))) + 2; // epochs + static stack + combined
  const stampSize = 96;
  const gap = 14;
  const leftPad = 24;
  const rowH = 175;
  const W = leftPad * 2 + maxCols * (stampSize + gap) + 20;
  const H = 95 + results.length * rowH + 20;

  const rowsSVG = results.map((r, rIdx) => {
    const y0 = 92 + rIdx * rowH;
    const v = r.verdict;
    const showEpochs = r.epochs.slice(0, 6);
    const cells = [];

    // 1) Static reference stack stamp
    if (r.staticStampUri) {
      cells.push({ uri: r.staticStampUri, top: "Static Stack", bot: `ctr ${v.staticCenterSnr}σ`, border: "#475569", cross: "#38bdf8" });
    }
    // 2) Individual moving-frame difference stamps
    for (const ep of showEpochs) {
      const dStr = new Date((ep.mjd - 40587) * 86400000).toISOString().slice(5, 16).replace("T", " ");
      cells.push({
        uri: ep.uri,
        top: `${dStr} (${ep.filter})`,
        bot: ep.valid ? `SNR ${ep.snr}σ` : "NaN/gap",
        border: ep.valid && ep.snr >= 3.0 ? "#38bdf8" : "#334155",
        cross: ep.valid && ep.snr >= 3.0 ? "#facc15" : "#64748b",
      });
    }
    // 3) Combined Shift-and-Stack stamp
    cells.push({
      uri: r.combinedUri,
      top: "SHIFT-AND-STACK",
      bot: `Comb ${v.combinedSnr}σ`,
      border: v.color,
      cross: v.color,
      bold: true,
    });

    const cellSVG = cells.map((c, cIdx) => {
      const x = leftPad + cIdx * (stampSize + gap);
      const y = y0 + 38;
      const cx = x + stampSize / 2, cy = y + stampSize / 2;
      return `
        <text x="${cx}" y="${y - 6}" text-anchor="middle" fill="${c.bold ? c.border : "#cbd5e1"}" font-size="9.5" font-weight="${c.bold ? "700" : "400"}">${esc(c.top)}</text>
        <rect x="${x - 1}" y="${y - 1}" width="${stampSize + 2}" height="${stampSize + 2}" fill="#020617" stroke="${c.border}" stroke-width="${c.bold ? "2.2" : "1.2"}"/>
        ${c.uri ? `<image x="${x}" y="${y}" width="${stampSize}" height="${stampSize}" image-rendering="pixelated" href="${c.uri}"/>` : ""}
        <circle cx="${cx}" cy="${cy}" r="11" fill="none" stroke="${c.cross}" stroke-width="1.3" stroke-dasharray="3,2"/>
        <text x="${cx}" y="${y + stampSize + 13}" text-anchor="middle" fill="${c.bold ? c.border : "#94a3b8"}" font-size="10" font-weight="${c.bold ? "700" : "400"}">${esc(c.bot)}</text>
      `;
    }).join("");

    const meta = r.target.distAU
      ? `D ~ ${r.target.distAU} AU | RA=${r.target.ra.toFixed(5)}°, Dec=+${r.target.dec.toFixed(5)}°`
      : `rate=(${r.target.vRaArcsecHr}, ${r.target.vDecArcsecHr})"/h | RA=${r.target.ra.toFixed(5)}°, Dec=+${r.target.dec.toFixed(5)}°`;

    return `
      <rect x="14" y="${y0 - 4}" width="${W - 28}" height="${rowH - 12}" rx="8" fill="#1e293b" stroke="#334155"/>
      <text x="${leftPad}" y="${y0 + 16}" fill="#f8fafc" font-size="13.5" font-weight="700">${esc(r.target.name)}</text>
      <text x="${leftPad + 275}" y="${y0 + 16}" fill="#94a3b8" font-size="11">${esc(meta)}</text>
      <rect x="${W - 275}" y="${y0 + 2}" width="250" height="20" rx="4" fill="${v.color}" fill-opacity="0.18" stroke="${v.color}"/>
      <text x="${W - 150}" y="${y0 + 16}" text-anchor="middle" fill="${v.color}" font-size="10.5" font-weight="700">${esc(v.verdict)}</text>
      ${cellSVG}
    `;
  }).join("");

  return `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}">
  <rect width="${W}" height="${H}" fill="#0f172a"/>
  <text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-family="Segoe UI, Arial, sans-serif" font-size="20" font-weight="700">Pan-STARRS1 Postage-Stamp Forensic Follow-Up Board</text>
  <text x="${W / 2}" y="54" text-anchor="middle" fill="#94a3b8" font-family="Segoe UI, Arial, sans-serif" font-size="12">Stamp FOV: ${(sizePx * 0.25).toFixed(1)}" × ${(sizePx * 0.25).toFixed(1)}" (${sizePx}×${sizePx} px) | Moving co-centered difference images + static reference stack + combined shift-and-stack</text>
  ${rowsSVG}
</svg>`;
}

// ======================== MAIN PIPELINE ========================
async function main() {
  const cli = parseCLI();
  if (cli.flags.has("help") || process.argv.length <= 2) {
    printHelp();
    process.exit(0);
  }

  const sizePx = cli.size ? Number(cli.size) : 44;
  const windowDays = cli.window ? Number(cli.window) : 14;
  const outSvg = path.resolve(cli.out || path.join(__dirname, "results", "followup_stamps.svg"));
  const outJson = path.resolve(cli.json || path.join(__dirname, "results", "followup_stamps.json"));
  fs.mkdirSync(path.dirname(outSvg), { recursive: true });
  fs.mkdirSync(path.dirname(outJson), { recursive: true });

  const targets = loadTargetsFromCLI(cli);
  if (targets.length === 0) {
    console.error("No targets matched your input flags. Run with --help for usage examples.");
    process.exit(1);
  }
  console.log(`=== FOLLOW-UP POSTAGE STAMPS (${targets.length} targets, ${sizePx}x${sizePx} px = ${(sizePx * 0.25).toFixed(1)}" FOV) ===`);

  const allResults = [];

  for (let i = 0; i < targets.length; i++) {
    const tgt = targets[i];
    console.log(`\n[${i + 1}/${targets.length}] ${tgt.name} (RA=${tgt.ra}, Dec=${tgt.dec}, MJD=${tgt.mjdRef})...`);

    // 1) Resolve exact warp list & survey (auto-detect DECam vs PS1 from manifest or --survey=decam)
    let warpList = [];
    let isDECam = (cli.survey || "").toLowerCase() === "decam" || (cli.catalog && /decam/i.test(path.basename(cli.catalog)));
    const candidateDirs = [];
    if (cli.catalog) {
      const catBase = path.basename(cli.catalog).replace(/_catalog\.json$/i, "");
      if (catBase) candidateDirs.push(path.join(__dirname, `data_${catBase}`));
    }
    candidateDirs.push(path.join(__dirname, "data_mosaic"));
    for (const dir of candidateDirs) {
      const tileManifestPath = tgt.tileId ? path.join(dir, tgt.tileId, "wild_manifest.json") : null;
      if (tileManifestPath && fs.existsSync(tileManifestPath)) {
        const tm = JSON.parse(fs.readFileSync(tileManifestPath, "utf8"));
        const cosD = Math.cos(tgt.dec * DEG);
        const skySepDeg = Math.hypot((tm.target.ra - tgt.ra) * cosD, tm.target.dec - tgt.dec);
        const mjdMatch = (tm.warps || []).some((w) => Math.abs(w.mjd - tgt.mjdRef) <= 1.0);
        if (skySepDeg <= 0.08 && mjdMatch) {
          if (tm.survey === "DECam_NSC_DR2") isDECam = true;
          warpList = tm.warps.map((w) => ({ filename: w.ps1Filename, url: w.decamUrl, filter: w.filter, mjd: w.mjd }));
    if (cli.flags.has("allNights")) {
      // Keep full multi-night manifest burst even for SCAN_B_KBO to test extrapolation to Nights 3-6!
    } else if (tgt.scan === "SCAN_A_FAST") {
      const lonN = isDECam ? SITE_LON.decam : SITE_LON.ps1;
      warpList = warpList.filter((w) => nightKey(w.mjd, lonN) === nightKey(tgt.mjdRef, lonN));
    } else if (tgt.scan === "SCAN_B_KBO") {
      warpList = warpList.filter((w) => w.mjd >= tgt.mjdRef - 0.1 && w.mjd <= tgt.mjdRef + 2.5);
    }
          break;
        }
      }
    }

    let refStackFits = null;
    const epochResults = [];

    if (isDECam) {
      // Query DECam NSC DR2 around target for off-burst reference frames (+ science epochs if not from manifest)
      const allNsc = await queryDECamNSC(tgt.ra, tgt.dec, 0.078);
      if (warpList.length === 0) {
        const maxWin = tgt.vRaArcsecHr != null ? 0.5 : windowDays;
        warpList = allNsc.filter((w) => Math.abs(w.mjd - tgt.mjdRef) <= maxWin).sort((a, b) => a.mjd - b.mjd).slice(0, 10);
      }
      const mjdMin = warpList.length ? Math.min(...warpList.map((w) => w.mjd)) : tgt.mjdRef;
      const mjdMax = warpList.length ? Math.max(...warpList.map((w) => w.mjd)) : tgt.mjdRef;
      // Pick 1 clean off-burst reference exposure per filter (from another night/year!)
      const refUrlByFilter = {};
      for (const flt of [...new Set(warpList.map((w) => w.filter))]) {
        const off = allNsc.filter((e) => e.filter === flt && (e.mjd < mjdMin - 2 || e.mjd > mjdMax + 2));
        if (off.length > 0) refUrlByFilter[flt] = off.sort((a, b) => b.exptime - a.exptime)[0].url;
      }
      const refFilter = warpList[0]?.filter || "r";
      refStackFits = await fetchLegacyDR10Stamp(tgt.ra, tgt.dec, sizePx, refFilter);
      if (!refStackFits && refUrlByFilter[refFilter]) {
        try { refStackFits = await fetchDECamStamp(refUrlByFilter[refFilter], tgt.ra, tgt.dec, sizePx); } catch {}
      }
      const fetchOneEpoch = async (w) => {
        const pred = predictTargetPosition(tgt, w.mjd);
        try {
          const [wFits, dr10Fits] = await Promise.all([
            fetchDECamStamp(w.url, pred.ra, pred.dec, sizePx),
            fetchLegacyDR10Stamp(pred.ra, pred.dec, sizePx, w.filter),
          ]);
          const sFits = dr10Fits || (refUrlByFilter[w.filter] ? await fetchDECamStamp(refUrlByFilter[w.filter], pred.ra, pred.dec, sizePx) : null);
          const sc = diffAndScoreStamp(wFits, sFits);
          let staticSnr = null;
          if (sFits) {
            const ss = robustStats(sFits.data);
            const cc = Math.round((sizePx - 1) / 2);
            let maxCore = -Infinity;
            for (let dy = -2; dy <= 2; dy++) {
              for (let dx = -2; dx <= 2; dx++) {
                const cv = sFits.data[(cc + dy) * sizePx + (cc + dx)];
                if (Number.isFinite(cv)) {
                  const z = (cv - ss.median) / ss.sigma;
                  if (z > maxCore) maxCore = z;
                }
              }
            }
            if (Number.isFinite(maxCore)) staticSnr = Number(maxCore.toFixed(1));
          }
          const uri = sc.valid ? arrayToBmpDataUri(sc.zStamp, sizePx, sizePx, -2, 8) : null;
          return { mjd: w.mjd, filter: w.filter, predRa: Number(pred.ra.toFixed(6)), predDec: Number(pred.dec.toFixed(6)), staticSnr, ...sc, uri };
        } catch (e) {
          return { mjd: w.mjd, filter: w.filter, valid: false, snr: null, error: e.message, uri: null };
        }
      };
      for (let k = 0; k < warpList.length; k += 4) {
        const batchRes = await Promise.all(warpList.slice(k, k + 4).map(fetchOneEpoch));
        epochResults.push(...batchRes);
      }
    } else {
      if (warpList.length === 0) {
        const queried = await queryPS1(tgt.ra, tgt.dec, "r,i,z", "warp");
        const maxWin = tgt.vRaArcsecHr != null ? 0.5 : windowDays;
        warpList = queried.filter((w) => Math.abs(w.mjd - tgt.mjdRef) <= maxWin).sort((a, b) => a.mjd - b.mjd).slice(0, 8);
      }

      // Fetch static stacks for needed filters at target's reference position
      const filtersNeeded = [...new Set(warpList.map((w) => w.filter))];
      const stackFileByFilter = {};
      const stackList = await queryPS1(tgt.ra, tgt.dec, filtersNeeded.join(","), "stack");
      for (const s of stackList) stackFileByFilter[s.filter] = s.filename;

      // Reference static stack cutout at t0
      const refFilter = warpList[0]?.filter || "r";
      refStackFits = stackFileByFilter[refFilter]
        ? await fetchPS1Fits(stackFileByFilter[refFilter], tgt.ra, tgt.dec, sizePx)
        : null;

      // Fetch moving-center warp & matching stack cutouts for each epoch
      for (const w of warpList) {
        const pred = predictTargetPosition(tgt, w.mjd);
        try {
          const wFits = await fetchPS1Fits(w.filename, pred.ra, pred.dec, sizePx);
          const sFits = stackFileByFilter[w.filter]
            ? await fetchPS1Fits(stackFileByFilter[w.filter], pred.ra, pred.dec, sizePx)
            : null;
          const sc = diffAndScoreStamp(wFits, sFits);
          let staticSnr = null;
          if (sFits) {
            const ss = robustStats(sFits.data);
            const cv = sFits.data[Math.round((sizePx - 1) / 2) * sizePx + Math.round((sizePx - 1) / 2)];
            if (Number.isFinite(cv)) staticSnr = Number(((cv - ss.median) / ss.sigma).toFixed(1));
          }
          const uri = sc.valid ? arrayToBmpDataUri(sc.zStamp, sizePx, sizePx, -2, 8) : null;
          epochResults.push({ mjd: w.mjd, filter: w.filter, predRa: Number(pred.ra.toFixed(6)), predDec: Number(pred.dec.toFixed(6)), staticSnr, ...sc, uri });
        } catch (e) {
          epochResults.push({ mjd: w.mjd, filter: w.filter, valid: false, snr: null, error: e.message, uri: null });
        }
      }
    }

    tgt.siteLonDeg = isDECam ? SITE_LON.decam : SITE_LON.ps1;
    const combinedZ = stackStamps(epochResults, sizePx, sizePx);
    const verdict = evaluateVerdict(tgt, epochResults, combinedZ, refStackFits, sizePx, sizePx);

    const refStats = refStackFits ? robustStats(refStackFits.data) : null;
    const staticStampUri = refStackFits
      ? arrayToBmpDataUri(refStackFits.data, sizePx, sizePx, refStats.median - 1 * refStats.sigma, refStats.median + 12 * refStats.sigma)
      : null;
    const combinedUri = arrayToBmpDataUri(combinedZ, sizePx, sizePx, -2, Math.max(8, verdict.combinedSnr * 0.7));

    console.log(
      `   Epochs (${epochResults.length}): SNRs = [${epochResults.map((e) => (e.valid ? e.snr : "NaN")).join(", ")}] | Combined = ${verdict.combinedSnr}σ | Static ctr = ${verdict.staticCenterSnr}σ`
    );
    console.log(`   >>> VERDICT: ${verdict.verdict} — ${verdict.note}`);

    allResults.push({
      target: tgt,
      verdict,
      staticStampUri,
      combinedUri,
      epochs: epochResults,
    });
  }

  // Save JSON (omitting base64 URIs & Float32Arrays for readability)
  const cleanJson = allResults.map((r) => ({
    name: r.target.name,
    ra: r.target.ra,
    dec: r.target.dec,
    mjdRef: r.target.mjdRef,
    scan: r.target.scan,
    distAU: r.target.distAU ?? null,
    verdict: r.verdict,
    epochs: r.epochs.map(({ mjd, filter, predRa, predDec, valid, snr, peakDx, peakDy, mfSigma, nullThr }) => ({ mjd, filter, predRa, predDec, valid, snr, peakDx, peakDy, mfSigma, nullThr })),
  }));
  fs.writeFileSync(outJson, JSON.stringify({ generatedAt: new Date().toISOString(), sizePx, targets: cleanJson }, null, 2));
  fs.writeFileSync(outSvg, generateForensicSVG(allResults, sizePx));

  console.log(`\nSaved forensic board SVG: ${outSvg}`);
  console.log(`Saved JSON summary:       ${outJson}`);
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  main().catch((err) => {
    console.error("FATAL:", err);
    process.exit(1);
  });
}
