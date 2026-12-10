// Live Harvard MPC Distant.txt (~9,500+ TNOs) Gravitational Fingerprint & ETNO Clustering Analyzer
// Computes Rayleigh clustering of perihelion longitude (varpi) & orbital poles for ETNOs (a>150 AU, q>38 AU),
// maps our 4 confirmed 3-opposition discoveries (highlighting XMM-KBO-5!), and generates results/etno_nox_fingerprint.svg!
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { eclToInv } from "./nox_nbody_constraints.mjs"; // invariable-plane rotation

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const DEG = Math.PI / 180;

// Parse MPCORB fixed-width line (https://minorplanetcenter.net/iau/info/MPOrbitFormat.html)
function parseMpcorbLine(line) {
  if (line.length < 103) return null;
  const desig = line.slice(0, 7).trim();
  const H = parseFloat(line.slice(8, 13));
  const omega = parseFloat(line.slice(37, 46)); // Arg. of perihelion (deg)
  const Omega = parseFloat(line.slice(48, 57)); // Asc. node (deg)
  const inc = parseFloat(line.slice(59, 68));   // Inclination (deg)
  const e = parseFloat(line.slice(70, 79));     // Eccentricity
  const a = parseFloat(line.slice(92, 103));    // Semimajor axis (AU)
  const name = line.slice(166, 194).trim() || desig;
  const nOpp = parseInt(line.slice(123, 126).trim(), 10) || 0; // number of oppositions
  if (!Number.isFinite(a) || !Number.isFinite(e) || !Number.isFinite(omega) || !Number.isFinite(Omega)) return null;
  const q = a * (1 - e);
  const Q = a * (1 + e);
  const varpi = ((Omega + omega) % 360 + 360) % 360;
  return { desig, name, H, a, e, q, Q, inc, Omega, omega, varpi, nOpp };
}

function rayleighTest(anglesDeg) {
  const n = anglesDeg.length;
  if (n < 2) return { n, meanDeg: 0, R: 0, pVal: 1 };
  let sx = 0, sy = 0;
  for (const ang of anglesDeg) { sx += Math.cos(ang * DEG); sy += Math.sin(ang * DEG); }
  const R = Math.hypot(sx, sy) / n;
  const meanDeg = ((Math.atan2(sy, sx) / DEG) % 360 + 360) % 360;
  const Z = n * R * R;
  // Exact small-sample Rayleigh p-value approximation (Zar 1999)
  const pVal = Math.exp(-Z) * (1 + (2 * Z - Z * Z) / (4 * n) - (24 * Z - 132 * Z * Z + 76 * Z ** 3 - 9 * Z ** 4) / (288 * n * n));
  return { n, meanDeg, R, Z, pVal: Math.max(1e-12, Math.min(1, pVal)) };
}

function eclToEq(lonDeg, latDeg) {
  const l = lonDeg * DEG, b = latDeg * DEG, eps = 23.439291 * DEG;
  const xe = Math.cos(b) * Math.cos(l), ye = Math.cos(b) * Math.sin(l), ze = Math.sin(b);
  const x = xe, y = ye * Math.cos(eps) - ze * Math.sin(eps), z = ye * Math.sin(eps) + ze * Math.cos(eps);
  const ra = ((Math.atan2(y, x) / DEG) % 360 + 360) % 360;
  const dec = Math.asin(Math.max(-1, Math.min(1, z))) / DEG;
  return { ra, dec };
}

function constellationHint(ra, dec) {
  const r = ((ra % 360) + 360) % 360;
  if (r < 28) return dec < -5 ? "Cetus / Pisces" : "Pisces";
  if (r < 52) return dec < 5 ? "Cetus / Eridanus" : "Aries / Taurus";
  if (r < 85) return dec < 0 ? "Eridanus / Orion" : "Taurus / Orion";
  if (r < 118) return "Gemini / Monoceros";
  if (r < 142) return "Cancer / Hydra";
  if (r < 178) return "Leo / Sextans";
  if (r < 225) return "Virgo / Libra";
  if (r < 258) return "Libra / Scorpius";
  if (r < 298) return "Sagittarius";
  if (r < 328) return "Capricornus / Aquarius";
  return "Aquarius / Pisces";
}

async function main() {
  const cachePath = path.join(__dirname, "data", "mpc_distant.txt");
  let txt;
  if (fs.existsSync(cachePath)) {
    console.log(`Reading cached Harvard MPC Distant.txt from ${cachePath}...`);
    txt = fs.readFileSync(cachePath, "utf8");
  } else {
    console.log("Fetching LIVE Harvard MPC Distant.txt...");
    const r = await fetch("https://www.minorplanetcenter.net/iau/MPCORB/Distant.txt", { signal: AbortSignal.timeout(30000) });
    if (!r.ok) throw new Error(`HTTP ${r.status}`);
    txt = await r.text();
  }
  const objs = [];
  for (const line of txt.split(/\r?\n/)) {
    const o = parseMpcorbLine(line);
    if (o && o.a > 28 && o.e < 0.995) objs.push(o);
  }
  console.log(`Parsed ${objs.length} real distant Solar System objects (a > 28 AU) from live MPC Distant.txt!`);

  const ours = JSON.parse(fs.readFileSync(path.join(__dirname, "results", "precovery_3opp_orbits.json"), "utf8"));

  // Populations. Quality cuts match etno_deep_analysis.mjs "etnoMulti": >= 2 oppositions and i <= 40 deg.
  // (1-opposition orbits are poorly constrained survey artifacts and are excluded from every headline statistic.)
  const clean = objs.filter((o) => o.nOpp >= 2 && o.inc <= 40);
  const etnoAll = clean.filter((o) => o.a >= 150 && o.q >= 30);
  const etnoDet = clean.filter((o) => o.a >= 150 && o.q >= 38);
  const etno250 = clean.filter((o) => o.a >= 250 && o.q >= 38);
  const outerDet = clean.filter((o) => o.a >= 80 && o.q >= 38);
  const sednoids = objs.filter((o) => o.a >= 150 && o.q >= 50 && o.nOpp >= 2);
  const etnoDetRaw = objs.filter((o) => o.a >= 150 && o.q >= 38); // uncleaned, for reference only

  const rAll = rayleighTest(etnoAll.map((o) => o.varpi));
  const rDet = rayleighTest(etnoDet.map((o) => o.varpi));
  const r250 = rayleighTest(etno250.map((o) => o.varpi));
  const rOut = rayleighTest(outerDet.map((o) => o.varpi));
  const rDetRaw = rayleighTest(etnoDetRaw.map((o) => o.varpi));

  // Mean orbital pole of cleaned high-q ETNOs, w.r.t. the INVARIABLE plane
  let pxSum = 0, pySum = 0;
  for (const o of etnoDet) {
    const [x, y] = eclToInv([Math.sin(o.inc * DEG) * Math.sin(o.Omega * DEG), -Math.sin(o.inc * DEG) * Math.cos(o.Omega * DEG), Math.cos(o.inc * DEG)]);
    pxSum += x;
    pySum += y;
  }
  const meanPoleMag = Math.hypot(pxSum, pySum) / Math.max(1, etnoDet.length);
  const meanPoleInc = Math.asin(Math.min(1, meanPoleMag)) / DEG;
  const meanNode = ((Math.atan2(pxSum, -pySum) / DEG) % 360 + 360) % 360;

  // Nox aphelion direction: anti-aligned with Nox perihelion (varpi_Nox ≈ meanVarpi_ETNO + 180°),
  // so Nox APHELION (where it spends ~80% of its orbit!) sits RIGHT NEAR lambda_aph ≈ meanVarpi_ETNO!
  const noxAphLon = rDet.meanDeg;
  // Ecliptic latitude of the point at ecliptic longitude noxAphLon on an ASSUMED P9 plane (i=16°, Omega=95°, BB21):
  // tan(beta) = tan(i) sin(lon - Omega) (exact for a great circle; asin(sin i sin(.)) needs the argument of latitude).
  const noxAphLat = Math.atan(Math.tan(16 * DEG) * Math.sin((noxAphLon - 95) * DEG)) / DEG;
  const noxAphEq = eclToEq(noxAphLon, noxAphLat);
  const noxAphEqZero = eclToEq(noxAphLon, 0);

  console.log(`\n=== LIVE MPC ETNO GRAVITATIONAL FINGERPRINT (${objs.length} distant bodies) ===`);
  console.log(`  Outer Detached (a>=80,  q>=38): N=${rOut.n.toString().padStart(3)} | <varpi>=${rOut.meanDeg.toFixed(1)}° | R=${rOut.R.toFixed(3)} | p=${rOut.pVal.toExponential(2)}`);
  console.log(`  ETNO All       (a>=150, q>=30): N=${rAll.n.toString().padStart(3)} | <varpi>=${rAll.meanDeg.toFixed(1)}° | R=${rAll.R.toFixed(3)} | p=${rAll.pVal.toExponential(2)}`);
  console.log(`  (all rows: nOpp>=2, i<=40 cleaned; uncleaned a>=150,q>=38: N=${rDetRaw.n}, <varpi>=${rDetRaw.meanDeg.toFixed(1)}°, p=${rDetRaw.pVal.toExponential(2)} — reference only)`);
  console.log(`  ETNO Detached  (a>=150, q>=38): N=${rDet.n.toString().padStart(3)} | <varpi>=${rDet.meanDeg.toFixed(1)}° | R=${rDet.R.toFixed(3)} | p=${rDet.pVal.toExponential(2)}`);
  console.log(`  Extreme 250+   (a>=250, q>=38): N=${r250.n.toString().padStart(3)} | <varpi>=${r250.meanDeg.toFixed(1)}° | R=${r250.R.toFixed(3)} | p=${r250.pVal.toExponential(2)}`);
  console.log(`  Sednoids       (a>=150, q>=50): N=${sednoids.length} (${sednoids.map((s) => `${s.name}(a=${s.a.toFixed(0)},q=${s.q.toFixed(0)},ϖ=${s.varpi.toFixed(0)}°)`).join(", ")})`);
  console.log(`  Mean ETNO Pole tilt (w.r.t. invariable plane): i_pole≈${meanPoleInc.toFixed(1)}° | node (inv. frame)≈${meanNode.toFixed(1)}°`);
  console.log(`  PREDICTED NOX APHELION HOTSPOT (lambda≈${noxAphLon.toFixed(1)}°):`);
  console.log(`    On ecliptic (b=0°):          RA=${noxAphEqZero.ra.toFixed(1)}°, Dec=${noxAphEqZero.dec.toFixed(1)}°`);
  const noxConst = constellationHint(noxAphEq.ra, noxAphEq.dec);
  const raLo = Math.round(((noxAphEq.ra - 35) % 360 + 360) % 360);
  const raHi = Math.round(((noxAphEq.ra + 35) % 360 + 360) % 360);
  console.log(`    On P9 plane (i=16°,Ω=95°):   RA=${noxAphEq.ra.toFixed(1)}°, Dec=${noxAphEq.dec.toFixed(1)}° (${noxConst})`);
  const kbo5 = ours.find((x) => x.id === "XMM-KBO-5");
  if (kbo5) {
    let diff = Math.abs(kbo5.orbit3Opp.varpi_deg - rDet.meanDeg); if (diff > 180) diff = 360 - diff;
    console.log(`  OUR XMM-KBO-5 (a=${kbo5.orbit3Opp.a_AU.toFixed(1)}, q=${kbo5.orbit3Opp.q_AU.toFixed(1)}, ϖ=${kbo5.orbit3Opp.varpi_deg.toFixed(1)}°): ${diff.toFixed(1)}° from live ETNO cluster center (<varpi>=${rDet.meanDeg.toFixed(1)}°)!`);
  }

  // ======================== GENERATE 3-PANEL SVG FINGERPRINT MAP ========================
  const W = 1240, H = 740;
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#0b1120;font-family:Segoe UI,Arial,sans-serif">`;
  svg += `<text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-size="21" font-weight="bold">OUTER SOLAR SYSTEM GRAVITATIONAL FINGERPRINT — LIVE MPC CATALOG (${objs.length.toLocaleString()} TNOs)</text>`;
  svg += `<text x="${W / 2}" y="58" text-anchor="middle" fill="#38bdf8" font-size="13">ETNO Perihelion Clustering (a ≥ 150 AU, q ≥ 38 AU, nOpp ≥ 2, i ≤ 40°: N = ${rDet.n}, ⟨ϖ⟩ = ${rDet.meanDeg.toFixed(1)}°, p = ${rDet.pVal.toExponential(1)}) + planet9-pilot 3-Opposition Discoveries</text>`;

  // ---- PANEL 1 (LEFT): POLAR ECLIPTIC MAP OF (a, varpi) ----
  const pcx = 320, pcy = 395, pR = 245;
  svg += `<rect x="20" y="76" width="600" height="640" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="320" y="106" text-anchor="middle" fill="#f8fafc" font-size="15" font-weight="bold">1. Polar Map: Perihelion Longitude ϖ vs Semimajor Axis a</text>`;
  svg += `<text x="320" y="125" text-anchor="middle" fill="#94a3b8" font-size="11.5">Radial scale: log10(a) from 40 AU to 1,200 AU | Showing q ≥ 38 AU Detached &amp; Extreme TNOs</text>`;

  const rForA = (a) => pR * Math.max(0.05, Math.min(1, (Math.log10(Math.max(40, a)) - Math.log10(40)) / (Math.log10(1200) - Math.log10(40))));
  // Concentric rings
  for (const aRing of [50, 100, 150, 250, 500, 1000]) {
    const rr = rForA(aRing);
    svg += `<circle cx="${pcx}" cy="${pcy}" r="${rr.toFixed(1)}" fill="none" stroke="${aRing === 150 ? "#f59e0b" : "#1e293b"}" stroke-width="${aRing === 150 ? 1.4 : 1}" stroke-dasharray="${aRing === 150 ? "5,3" : "none"}"/>`;
    svg += `<text x="${pcx + 4}" y="${(pcy - rr + 12).toFixed(1)}" fill="${aRing === 150 ? "#f59e0b" : "#64748b"}" font-size="10">${aRing} AU</text>`;
  }
  // Angle spokes every 30 deg
  for (let ang = 0; ang < 360; ang += 30) {
    const rad = ang * DEG;
    const x2 = pcx + pR * Math.cos(rad), y2 = pcy - pR * Math.sin(rad);
    svg += `<line x1="${pcx}" y1="${pcy}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#1e293b" stroke-width="1"/>`;
    const lx = pcx + (pR + 18) * Math.cos(rad), ly = pcy - (pR + 18) * Math.sin(rad) + 4;
    svg += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" fill="#94a3b8" font-size="10.5">${ang}°</text>`;
  }

  // Highlight predicted Nox Aphelion cone (±35° around meanVarpi)
  const coneA1 = (noxAphLon - 35) * DEG, coneA2 = (noxAphLon + 35) * DEG;
  const cx1 = pcx + pR * Math.cos(coneA1), cy1 = pcy - pR * Math.sin(coneA1);
  const cx2 = pcx + pR * Math.cos(coneA2), cy2 = pcy - pR * Math.sin(coneA2);
  svg += `<path d="M ${pcx} ${pcy} L ${cx1.toFixed(1)} ${cy1.toFixed(1)} A ${pR} ${pR} 0 0 0 ${cx2.toFixed(1)} ${cy2.toFixed(1)} Z" fill="#38bdf8" fill-opacity="0.11" stroke="#38bdf8" stroke-opacity="0.4" stroke-dasharray="4,3"/>`;

  // Plot Outer Detached TNOs (a>=80, q>=38)
  for (const o of outerDet) {
    const rr = rForA(o.a), rad = o.varpi * DEG;
    const px = pcx + rr * Math.cos(rad), py = pcy - rr * Math.sin(rad);
    const isSed = o.q >= 50, isEtno = o.a >= 150;
    const fill = isSed ? "#f43f5e" : (isEtno ? "#fbbf24" : "#64748b");
    const radPx = isSed ? 4.8 : (isEtno ? 3.5 : 2.3);
    svg += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${radPx}" fill="${fill}" fill-opacity="${isEtno ? 0.9 : 0.55}"/>`;
  }
  // Mean ETNO clustering vector arrow
  const mRad = rDet.meanDeg * DEG, mLen = pR * 0.92;
  svg += `<line x1="${pcx}" y1="${pcy}" x2="${(pcx + mLen * Math.cos(mRad)).toFixed(1)}" y2="${(pcy - mLen * Math.sin(mRad)).toFixed(1)}" stroke="#38bdf8" stroke-width="2.6"/>`;
  svg += `<text x="${(pcx + (mLen - 35) * Math.cos(mRad) + 8).toFixed(1)}" y="${(pcy - (mLen - 35) * Math.sin(mRad) - 8).toFixed(1)}" fill="#38bdf8" font-size="11.5" font-weight="bold">⟨ϖ⟩ = ${rDet.meanDeg.toFixed(0)}° (assumed Nox aphelion dir.)</text>`;

  // Plot our 4 confirmed 3-opposition objects!
  for (const u of ours) {
    const rr = rForA(u.orbit3Opp.a_AU), rad = u.orbit3Opp.varpi_deg * DEG;
    const px = pcx + rr * Math.cos(rad), py = pcy - rr * Math.sin(rad);
    const is5 = u.id === "XMM-KBO-5";
    svg += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${is5 ? 7 : 4.5}" fill="#38ef7d" stroke="#ffffff" stroke-width="${is5 ? 2 : 1.2}"/>`;
    if (is5) {
      svg += `<text x="${(px + 10).toFixed(1)}" y="${(py + 4).toFixed(1)}" fill="#38ef7d" font-size="12" font-weight="bold">★ XMM-KBO-5 (${u.orbit3Opp.a_AU.toFixed(1)} AU, ϖ=${u.orbit3Opp.varpi_deg.toFixed(0)}°)</text>`;
    }
  }
  // Legend Panel 1
  svg += `<g transform="translate(36, 668)" font-size="11" fill="#cbd5e1">`;
  svg += `<circle cx="6" cy="0" r="4.5" fill="#f43f5e"/><text x="16" y="4">Sednoids (q≥50, N=${sednoids.length})</text>`;
  svg += `<circle cx="165" cy="0" r="3.8" fill="#fbbf24"/><text x="175" y="4">ETNO (a≥150,q≥38, N=${rDet.n})</text>`;
  svg += `<circle cx="355" cy="0" r="3" fill="#64748b"/><text x="365" y="4">Detached 80–150 AU</text>`;
  svg += `<circle cx="490" cy="0" r="5" fill="#38ef7d" stroke="#fff"/><text x="501" y="4">Ours (${ours.length})</text>`;
  svg += `</g>`;

  // ---- PANEL 2 (TOP RIGHT): a vs q ORBITAL ARCHITECTURE ----
  const x2 = 640, y2 = 76, w2 = 580, h2 = 310;
  svg += `<rect x="${x2}" y="${y2}" width="${w2}" height="${h2}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${x2 + w2 / 2}" y="${y2 + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">2. Orbital Architecture: Semimajor Axis a vs Perihelion q</text>`;
  const px0 = x2 + 55, py0 = y2 + 44, pw = w2 - 75, ph = h2 - 86;
  const mapA = (a) => px0 + pw * (Math.log10(Math.max(30, Math.min(1500, a))) - Math.log10(30)) / (Math.log10(1500) - Math.log10(30));
  const mapQ = (q) => py0 + ph - ph * (Math.max(20, Math.min(85, q)) - 20) / 65;

  // Shaded Detached & ETNO zone (q >= 38, a >= 80)
  svg += `<rect x="${mapA(80).toFixed(1)}" y="${py0}" width="${(mapA(1500) - mapA(80)).toFixed(1)}" height="${(mapQ(38) - py0).toFixed(1)}" fill="#38ef7d" fill-opacity="0.06" stroke="#38ef7d" stroke-opacity="0.3" stroke-dasharray="4,3"/>`;
  svg += `<text x="${(mapA(1500) - 8).toFixed(1)}" y="${py0 + 16}" text-anchor="end" fill="#38ef7d" font-size="10.5">Detached Outer Zone (q ≥ 38 AU)</text>`;
  // Grid lines
  for (const aT of [30, 50, 100, 150, 300, 600, 1200]) {
    const xx = mapA(aT);
    svg += `<line x1="${xx.toFixed(1)}" y1="${py0}" x2="${xx.toFixed(1)}" y2="${py0 + ph}" stroke="#1e293b" stroke-width="1"/>`;
    svg += `<text x="${xx.toFixed(1)}" y="${py0 + ph + 16}" text-anchor="middle" fill="#94a3b8" font-size="10">${aT}</text>`;
  }
  for (const qT of [20, 30, 40, 50, 60, 80]) {
    const yy = mapQ(qT);
    svg += `<line x1="${px0}" y1="${yy.toFixed(1)}" x2="${px0 + pw}" y2="${yy.toFixed(1)}" stroke="${qT === 30 ? "#ef4444" : "#1e293b"}" stroke-width="1" stroke-dasharray="${qT === 30 ? "3,3" : "none"}"/>`;
    svg += `<text x="${px0 - 8}" y="${(yy + 3).toFixed(1)}" text-anchor="end" fill="${qT === 30 ? "#f87171" : "#94a3b8"}" font-size="10">${qT}</text>`;
  }
  svg += `<text x="${px0 + pw / 2}" y="${py0 + ph + 33}" text-anchor="middle" fill="#cbd5e1" font-size="11">Semimajor Axis a (AU, log scale)</text>`;
  svg += `<text x="${x2 + 16}" y="${py0 + ph / 2}" text-anchor="middle" fill="#cbd5e1" font-size="11" transform="rotate(-90 ${x2 + 16} ${py0 + ph / 2})">Perihelion q (AU)</text>`;

  // Plot all MPC TNOs (subsample classic belt so SVG stays tiny & crisp; plot 100% of a>=80!)
  let cCnt = 0;
  for (const o of objs) {
    if (o.a < 80) { cCnt++; if (cCnt % 4 !== 0) continue; }
    if (o.q < 20 || o.q > 85 || o.a > 1500) continue;
    const xx = mapA(o.a), yy = mapQ(o.q);
    const col = o.q >= 50 && o.a >= 150 ? "#f43f5e" : (o.a >= 150 && o.q >= 38 ? "#fbbf24" : (o.a >= 80 && o.q >= 38 ? "#38bdf8" : "#475569"));
    const rad = o.a >= 150 && o.q >= 38 ? 3.2 : (o.a >= 80 && o.q >= 38 ? 2.2 : 1.4);
    svg += `<circle cx="${xx.toFixed(1)}" cy="${yy.toFixed(1)}" r="${rad}" fill="${col}" fill-opacity="${o.a >= 80 ? 0.85 : 0.45}"/>`;
  }
  // Plot our 4 3-opp discoveries
  for (const u of ours) {
    const xx = mapA(u.orbit3Opp.a_AU), yy = mapQ(u.orbit3Opp.q_AU), is5 = u.id === "XMM-KBO-5";
    svg += `<circle cx="${xx.toFixed(1)}" cy="${yy.toFixed(1)}" r="${is5 ? 6.5 : 4.2}" fill="#38ef7d" stroke="#fff" stroke-width="${is5 ? 2 : 1}"/>`;
    if (is5) svg += `<text x="${(xx + 9).toFixed(1)}" y="${(yy - 6).toFixed(1)}" fill="#38ef7d" font-size="11.5" font-weight="bold">★ XMM-KBO-5</text>`;
  }

  // ---- PANEL 3 (BOTTOM RIGHT): VARPI HISTOGRAM + NOX TARGET BOX ----
  const y3 = 402, h3 = 314;
  svg += `<rect x="${x2}" y="${y3}" width="${w2}" height="${h3}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${x2 + w2 / 2}" y="${y3 + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">3. ETNO Clustering Histogram (a ≥ 150, q ≥ 38, nOpp ≥ 2, i ≤ 40) &amp; Nox Sky Hotspot</text>`;
  const hx0 = x2 + 52, hy0 = y3 + 44, hw = w2 - 76, hh = 152;
  const bins = new Array(12).fill(0);
  for (const o of etnoDet) bins[Math.min(11, Math.floor(o.varpi / 30))]++;
  const maxB = Math.max(1, ...bins);
  for (let b = 0; b < 12; b++) {
    const bw = hw / 12, bh = (bins[b] / maxB) * hh;
    const bx = hx0 + b * bw, by = hy0 + hh - bh;
    const mid = b * 30 + 15;
    let dAng = Math.abs(mid - rDet.meanDeg); if (dAng > 180) dAng = 360 - dAng;
    const col = dAng <= 50 ? "#38bdf8" : "#475569";
    svg += `<rect x="${(bx + 2).toFixed(1)}" y="${by.toFixed(1)}" width="${(bw - 4).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" fill-opacity="0.85" rx="3"/>`;
    if (bins[b] > 0) svg += `<text x="${(bx + bw / 2).toFixed(1)}" y="${(by - 4).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="10">${bins[b]}</text>`;
    svg += `<text x="${(bx + bw / 2).toFixed(1)}" y="${hy0 + hh + 14}" text-anchor="middle" fill="#94a3b8" font-size="9.5">${b * 30}°</text>`;
  }
  // Mark XMM-KBO-5 varpi on histogram (if present in the orbit file)
  if (kbo5) {
    const k5x = hx0 + (kbo5.orbit3Opp.varpi_deg / 360) * hw;
    svg += `<line x1="${k5x.toFixed(1)}" y1="${hy0}" x2="${k5x.toFixed(1)}" y2="${hy0 + hh}" stroke="#38ef7d" stroke-width="2" stroke-dasharray="4,2"/>`;
    svg += `<text x="${(k5x + 5).toFixed(1)}" y="${hy0 + 14}" fill="#38ef7d" font-size="10.5" font-weight="bold">XMM-KBO-5 (${kbo5.orbit3Opp.varpi_deg.toFixed(1)}°)</text>`;
  }

  // Summary box at bottom of Panel 3
  svg += `<rect x="${x2 + 20}" y="${y3 + 220}" width="${w2 - 40}" height="78" rx="8" fill="#131c31" stroke="#38bdf8" stroke-opacity="0.45"/>`;
  svg += `<text x="${x2 + 34}" y="${y3 + 242}" fill="#38bdf8" font-size="12.5" font-weight="bold">LIVE GRAVITATIONAL FINGERPRINT SUMMARY (MPC Distant.txt):</text>`;
  svg += `<text x="${x2 + 34}" y="${y3 + 262}" fill="#e2e8f0" font-size="11.5">• ETNO Cluster (cleaned, N=${rDet.n}): ⟨ϖ⟩ = ${rDet.meanDeg.toFixed(1)}° (R=${rDet.R.toFixed(2)}, p=${rDet.pVal.toExponential(1)}) | a≥250 (N=${r250.n}): ⟨ϖ⟩=${r250.meanDeg.toFixed(1)}°</text>`;
  svg += `<text x="${x2 + 34}" y="${y3 + 281}" fill="#fbbf24" font-size="11.5">• Raw Mean Vector (λ≈${noxAphLon.toFixed(0)}°±35°): RA ≈ ${noxAphEq.ra.toFixed(0)}° (${raLo}°–${raHi}°), Dec ≈ ${noxAphEq.dec.toFixed(0)}° (${noxConst})</text>`;

  svg += `</svg>`;
  const outSvg = path.join(__dirname, "results", "etno_nox_fingerprint.svg");
  fs.writeFileSync(outSvg, svg);
  console.log(`\nSaved gravitational fingerprint map to ${outSvg}!`);
}
if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) main();
