// 3D Symplectic Hybrid Wisdom-Holman N-Body Stability & Planet 9 Parameter-Space Constrainer
// Zero-dependency multi-threaded Node.js (worker_threads) for planet9-pilot
//
// Physics:
//  - Exact Universal-Variable Keplerian Drift (Lagrange f, g, fdot, gdot via Stumpff c2, c3)
//  - Exact 4-Giant-Planet (J, S, U, N) Quadrupole J2 Potential (S2 = sum m_j a_j^2 = 0.11472 AU^2)
//  - Full 3D Direct + Indirect Heliocentric Gravitational Perturbation from Planet 9 / Nox
//  - Automatic Hybrid RK4 Sub-Stepping on Close Encounters (predicted closest approach < 40 AU from Planet 9 during the step)
//  - Frame: BARYCENTRIC, INVARIABLE-PLANE coordinates (z = invariable pole; the J2 axis of the averaged giant-planet ring).
//    MPC heliocentric ecliptic osculating elements -> heliocentric state (mu = Sun) -> + Sun's barycentric offset
//    from the four giants at the MPC epoch -> rotated into the invariable frame. Reported elements are rotated back
//    to the J2000 ecliptic.
//  - Real 2026 MPC Distant.txt orbital elements for 8 flagship ultra-detached ETNOs:
//      Sedna, 2012 VP113, Leleakuhonua, 2023 KQ14 ("Ammonite"), 2021 RR205, 2017 OF201, 2013 SY99, Alicanto
//
// Outputs:
//  - results/nox_nbody_constraints.json
//  - results/nox_nbody_constraints.svg (4-panel stability & narrowed sky-zone map)

import fs from "node:fs";
import path from "node:path";
import os from "node:os";
import { fileURLToPath } from "node:url";
import { Worker, isMainThread, parentPort, workerData } from "node:worker_threads";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

const DEG = Math.PI / 180;
const RAD = 180 / Math.PI;
const MU_SUN = 4 * Math.PI * Math.PI; // AU^3 / yr^2
const M_EARTH_IN_MSUN = 3.0034896e-6;

// Exact Solar System giant planets (J, S, U, N)
const GIANTS = [
  { m: 9.547919e-4, a: 5.2044 },
  { m: 2.858860e-4, a: 9.5826 },
  { m: 4.366244e-5, a: 19.2012 },
  { m: 5.151389e-5, a: 30.0470 },
];
const M_GIANTS = GIANTS.reduce((s, g) => s + g.m, 0);
const MU_IN = MU_SUN * (1 + M_GIANTS); // Central mass Sun + 4 giants
const S2_GIANTS = GIANTS.reduce((s, g) => s + g.m * g.a * g.a, 0); // 0.11472 AU^2
const J2_COEFF = 0.75 * MU_SUN * S2_GIANTS; // 3/4 * mu_sun * S2

// ======================== REFERENCE PLANE ========================
// Invariable plane w.r.t. the J2000 ecliptic (Souami & Souchay 2012): node 107.582 deg, inclination 1.578 deg.
export const INV_OMEGA_DEG = 107.582;
export const INV_INC_DEG = 1.578;
const cIO = Math.cos(INV_OMEGA_DEG * DEG), sIO = Math.sin(INV_OMEGA_DEG * DEG);
const cII = Math.cos(INV_INC_DEG * DEG), sII = Math.sin(INV_INC_DEG * DEG);
// Ecliptic -> invariable frame: R = Rx(i_inv) Rz(Omega_inv) (x = invariable ascending node, z = invariable pole)
export function eclToInv([x, y, z]) {
  const x1 = cIO * x + sIO * y, y1 = -sIO * x + cIO * y;
  return [x1, cII * y1 + sII * z, -sII * y1 + cII * z];
}
export function invToEcl([x, y, z]) {
  const y1 = cII * y - sII * z, z1 = sII * y + cII * z;
  return [cIO * x - sIO * y1, sIO * x + cIO * y1, z1];
}
function rotState(s6, fn) {
  return [...fn([s6[0], s6[1], s6[2]]), ...fn([s6[3], s6[4], s6[5]])];
}

// Ecliptic (lon, lat) of the point with argument of latitude u on an orbit (inc, Omega), from its 3D unit vector.
// lat = asin(sin i sin u) exactly; lon is the true ecliptic longitude (NOT Omega + u).
export function eclLatLonFromElements(incDeg, OmDeg, uDeg) {
  const i = incDeg * DEG, O = OmDeg * DEG, u = uDeg * DEG;
  const x = Math.cos(O) * Math.cos(u) - Math.sin(O) * Math.sin(u) * Math.cos(i);
  const y = Math.sin(O) * Math.cos(u) + Math.cos(O) * Math.sin(u) * Math.cos(i);
  const z = Math.sin(u) * Math.sin(i);
  return { lon: ((Math.atan2(y, x) * RAD) % 360 + 360) % 360, lat: Math.asin(Math.max(-1, Math.min(1, z))) * RAD };
}

// Pole-warp metric robust to particle deaths: compare the tilt (w.r.t. the frame z-axis = invariable pole) of the
// mean unit pole of the SURVIVING subset at the end with the tilt of the mean initial pole of the SAME subset.
// Tilt (not the full vector) is used so the common J2 nodal precession about z does not register as warp.
export function poleWarpDeg(initPoles, finalPoles, alive) {
  const a = [0, 0, 0], b = [0, 0, 0];
  let n = 0;
  for (let k = 0; k < initPoles.length; k++) {
    if (!alive[k]) continue;
    for (let j = 0; j < 3; j++) { a[j] += initPoles[k][j]; b[j] += finalPoles[k][j]; }
    n++;
  }
  if (n === 0) return { warpDeg: 0, tiltInitDeg: 0, tiltFinalDeg: 0, nodeFinalDeg: 0, n };
  const tilt = (v) => Math.acos(Math.max(-1, Math.min(1, v[2] / Math.hypot(v[0], v[1], v[2])))) * RAD;
  const tI = tilt(a), tF = tilt(b);
  return { warpDeg: Math.abs(tF - tI), tiltInitDeg: tI, tiltFinalDeg: tF, nodeFinalDeg: ((Math.atan2(b[0], -b[1]) * RAD) % 360 + 360) % 360, n };
}

function unitPole(st, off) {
  const x = st[off], y = st[off + 1], z = st[off + 2], vx = st[off + 3], vy = st[off + 4], vz = st[off + 5];
  const hx = y * vz - z * vy, hy = z * vx - x * vz, hz = x * vy - y * vx;
  const h = Math.hypot(hx, hy, hz);
  return [hx / h, hy / h, hz / h];
}

// Energy of the integrated Hamiltonian for a body around the central mass mu with the giant-ring J2 term:
// E = v^2/2 - mu/r + Phi_J2,  Phi_J2 = (J2_COEFF/3) r^-3 (3 z^2/r^2 - 1)  (z along the invariable pole).
// Conserved exactly by the dynamics when m_P9 = 0; with P9 present it is NOT conserved (time-dependent forcing).
function energyKJ2(st, off, mu) {
  const x = st[off], y = st[off + 1], z = st[off + 2];
  const r2 = x * x + y * y + z * z, r = Math.sqrt(r2);
  const v2 = st[off + 3] ** 2 + st[off + 4] ** 2 + st[off + 5] ** 2;
  return 0.5 * v2 - mu / r + (J2_COEFF / 3) / (r2 * r) * (3 * z * z / r2 - 1);
}

// Sun's barycentric state (J2000 ecliptic, AU, AU/yr) from the four giants at decimal year `yr`.
// ponytail: circular, coplanar giant orbits with J2000 mean longitudes — mm-level accuracy is not needed for a ~0.01 AU offset.
const GIANT_L0_DEG = [34.396, 49.954, 313.238, 304.880];
function sunBarycentricState(yr) {
  const s = [0, 0, 0, 0, 0, 0];
  GIANTS.forEach((g, j) => {
    const n = (2 * Math.PI) / Math.pow(g.a, 1.5);
    const L = GIANT_L0_DEG[j] * DEG + n * (yr - 2000.0);
    const f = -g.m / (1 + M_GIANTS);
    s[0] += f * g.a * Math.cos(L); s[1] += f * g.a * Math.sin(L);
    s[3] += f * -g.a * n * Math.sin(L); s[4] += f * g.a * n * Math.cos(L);
  });
  return s;
}

// MPC packed epoch (e.g. "K24AH") -> decimal year
function unpackMpcEpoch(p) {
  const dig = (c) => (/[0-9]/.test(c) ? +c : c.charCodeAt(0) - 55); // A=10 ... V=31
  const yr = (p.charCodeAt(0) - 55) * 100 + +p.slice(1, 3); // I=18, J=19, K=20
  const doy = (Date.UTC(yr, dig(p[3]) - 1, dig(p[4])) - Date.UTC(yr, 0, 1)) / 86400000;
  return yr + doy / 365.25;
}

// ======================== ORBITAL ELEMENT CONVERSIONS ========================
function solveKeplerE(M, e) {
  let E = M + e * Math.sin(M);
  for (let i = 0; i < 12; i++) {
    const f = E - e * Math.sin(E) - M;
    const dE = f / (1 - e * Math.cos(E));
    E -= dE;
    if (Math.abs(dE) < 1e-13) break;
  }
  return E;
}

function elementsToState(a, e, incDeg, OmDeg, omDeg, MDeg, mu = MU_IN) {
  const inc = incDeg * DEG, Om = OmDeg * DEG, om = omDeg * DEG;
  const M = ((MDeg % 360 + 360) % 360) * DEG;
  const E = solveKeplerE(M, e);
  const cosE = Math.cos(E), sinE = Math.sin(E);
  const r = a * (1 - e * cosE);
  const sqrt1me2 = Math.sqrt(1 - e * e);
  const xOrb = a * (cosE - e);
  const yOrb = a * sqrt1me2 * sinE;
  const vFac = Math.sqrt(mu * a) / r;
  const vxOrb = -vFac * sinE;
  const vyOrb = vFac * sqrt1me2 * cosE;

  const cO = Math.cos(Om), sO = Math.sin(Om);
  const co = Math.cos(om), so = Math.sin(om);
  const ci = Math.cos(inc), si = Math.sin(inc);

  const Px = cO * co - sO * so * ci;
  const Py = sO * co + cO * so * ci;
  const Pz = so * si;
  const Qx = -cO * so - sO * co * ci;
  const Qy = -sO * so + cO * co * ci;
  const Qz = co * si;

  return [
    Px * xOrb + Qx * yOrb,
    Py * xOrb + Qy * yOrb,
    Pz * xOrb + Qz * yOrb,
    Px * vxOrb + Qx * vyOrb,
    Py * vxOrb + Qy * vyOrb,
    Pz * vxOrb + Qz * vyOrb,
  ];
}

function stateToElements(x, y, z, vx, vy, vz, mu = MU_IN) {
  const r = Math.hypot(x, y, z);
  const v2 = vx * vx + vy * vy + vz * vz;
  const hx = y * vz - z * vy;
  const hy = z * vx - x * vz;
  const hz = x * vy - y * vx;
  const h = Math.hypot(hx, hy, hz);
  const eps = 0.5 * v2 - mu / r;
  const a = Math.abs(eps) > 1e-14 ? -mu / (2 * eps) : 1e9;
  const rdotv = x * vx + y * vy + z * vz;
  const ex = ((v2 - mu / r) * x - rdotv * vx) / mu;
  const ey = ((v2 - mu / r) * y - rdotv * vy) / mu;
  const ez = ((v2 - mu / r) * z - rdotv * vz) / mu;
  const e = Math.hypot(ex, ey, ez);
  const q = a > 0 ? a * (1 - e) : (h * h) / (mu * (1 + e));
  const inc = Math.acos(Math.max(-1, Math.min(1, hz / Math.max(1e-15, h)))) * RAD;
  const nx = -hy, ny = hx, n = Math.hypot(nx, ny);
  let Om = n > 1e-12 ? Math.acos(Math.max(-1, Math.min(1, nx / n))) * RAD : 0;
  if (ny < 0) Om = 360 - Om;
  let om = 0;
  if (n > 1e-12 && e > 1e-10) {
    om = Math.acos(Math.max(-1, Math.min(1, (nx * ex + ny * ey) / (n * e)))) * RAD;
    if (ez < 0) om = 360 - om;
  }
  const varpi = ((Om + om) % 360 + 360) % 360;
  const px = Math.sin(inc * DEG) * Math.sin(Om * DEG);
  const py = -Math.sin(inc * DEG) * Math.cos(Om * DEG);
  return { a, e, q, inc, Om, om, varpi, r, eps, px, py };
}

// Zero-allocation in-place universal Kepler drift on state array `st` at offset `off` (6 floats)
function keplerDriftInPlace(st, off, mu, dt) {
  const x0 = st[off], y0 = st[off + 1], z0 = st[off + 2];
  const vx0 = st[off + 3], vy0 = st[off + 4], vz0 = st[off + 5];
  const r0 = Math.hypot(x0, y0, z0);
  const v02 = vx0 * vx0 + vy0 * vy0 + vz0 * vz0;
  const alpha = 2 / r0 - v02 / mu;
  const rdotv0 = x0 * vx0 + y0 * vy0 + z0 * vz0;
  const sqrtMu = Math.sqrt(mu);
  const rvOverSm = rdotv0 / sqrtMu;

  let chi = alpha > 1e-9 ? sqrtMu * dt * alpha : (sqrtMu * dt) / r0;
  let psi = 0, c2 = 0.5, c3 = 1 / 6, r = r0;
  for (let iter = 0; iter < 12; iter++) {
    const chi2 = chi * chi;
    psi = alpha * chi2;
    if (psi > 1e-6) {
      const s = Math.sqrt(psi);
      c2 = (1 - Math.cos(s)) / psi;
      c3 = (s - Math.sin(s)) / (psi * s);
    } else if (psi < -1e-6) {
      const s = Math.sqrt(-psi);
      c2 = (1 - Math.cosh(s)) / psi;
      c3 = (Math.sinh(s) - s) / (-psi * s);
    } else {
      c2 = 0.5 - psi / 24 + (psi * psi) / 720;
      c3 = 1 / 6 - psi / 120 + (psi * psi) / 5040;
    }
    r = chi2 * c2 + rvOverSm * chi * (1 - psi * c3) + r0 * (1 - psi * c2);
    const f = chi2 * chi * c3 + rvOverSm * chi2 * c2 + r0 * chi * (1 - psi * c3) - sqrtMu * dt;
    const dChi = f / (r > 1e-12 ? r : 1e-12);
    chi -= dChi;
    if (Math.abs(dChi) < 1e-11 * (Math.abs(chi) > 1 ? Math.abs(chi) : 1)) break;
  }
  const chi2 = chi * chi;
  const f = 1 - (chi2 / r0) * c2;
  const g = dt - (chi2 * chi / sqrtMu) * c3;
  const gdot = 1 - (chi2 / r) * c2;
  const fdot = (sqrtMu / (r * r0)) * chi * (psi * c3 - 1);

  st[off] = f * x0 + g * vx0;
  st[off + 1] = f * y0 + g * vy0;
  st[off + 2] = f * z0 + g * vz0;
  st[off + 3] = fdot * x0 + gdot * vx0;
  st[off + 4] = fdot * y0 + gdot * vy0;
  st[off + 5] = fdot * z0 + gdot * vz0;
}

// Compute perturbation acceleration (J2 + Planet 9 direct & indirect)
function kickSingle(st, off, p9, mu9, dt) {
  const x = st[off], y = st[off + 1], z = st[off + 2];
  const r2 = x * x + y * y + z * z;
  const invR2 = 1 / r2;
  const invR5 = invR2 * invR2 * Math.sqrt(invR2);
  const z2r2 = 5 * z * z * invR2;
  const fJ2 = -J2_COEFF * invR5;
  let ax = fJ2 * x * (1 - z2r2);
  let ay = fJ2 * y * (1 - z2r2);
  let az = fJ2 * z * (3 - z2r2);

  if (mu9 > 0) {
    const dx = p9[0] - x, dy = p9[1] - y, dz = p9[2] - z;
    const d2 = dx * dx + dy * dy + dz * dz + 1e-8; // tiny softening ~0.0001 AU
    const invD3 = 1 / (d2 * Math.sqrt(d2));
    const r9_2 = p9[0] * p9[0] + p9[1] * p9[1] + p9[2] * p9[2];
    const invR9_3 = 1 / (r9_2 * Math.sqrt(r9_2));
    ax += mu9 * (dx * invD3 - p9[0] * invR9_3);
    ay += mu9 * (dy * invD3 - p9[1] * invR9_3);
    az += mu9 * (dz * invD3 - p9[2] * invR9_3);
  }
  st[off + 3] += ax * dt;
  st[off + 4] += ay * dt;
  st[off + 5] += az * dt;
}

function kickP9J2(p9, dt) {
  const x = p9[0], y = p9[1], z = p9[2];
  const r2 = x * x + y * y + z * z;
  const invR2 = 1 / r2;
  const invR5 = invR2 * invR2 * Math.sqrt(invR2);
  const z2r2 = 5 * z * z * invR2;
  const fJ2 = -J2_COEFF * invR5;
  p9[3] += fJ2 * x * (1 - z2r2) * dt;
  p9[4] += fJ2 * y * (1 - z2r2) * dt;
  p9[5] += fJ2 * z * (3 - z2r2) * dt;
}

// RK4 sub-stepper for accurate close encounters (particle + P9 together!)
function fullAccelParticle(x, y, z, p9x, p9y, p9z, mu9) {
  const r2 = x * x + y * y + z * z;
  const invR = 1 / Math.sqrt(r2), invR2 = invR * invR, invR3 = invR2 * invR, invR5 = invR3 * invR2;
  const z2r2 = 5 * z * z * invR2;
  const fJ2 = -J2_COEFF * invR5;
  let ax = -MU_IN * x * invR3 + fJ2 * x * (1 - z2r2);
  let ay = -MU_IN * y * invR3 + fJ2 * y * (1 - z2r2);
  let az = -MU_IN * z * invR3 + fJ2 * z * (3 - z2r2);
  if (mu9 > 0) {
    const dx = p9x - x, dy = p9y - y, dz = p9z - z;
    const d2 = dx * dx + dy * dy + dz * dz + 1e-8;
    const invD3 = 1 / (d2 * Math.sqrt(d2));
    const r9_2 = p9x * p9x + p9y * p9y + p9z * p9z;
    const invR9_3 = 1 / (r9_2 * Math.sqrt(r9_2));
    ax += mu9 * (dx * invD3 - p9x * invR9_3);
    ay += mu9 * (dy * invD3 - p9y * invR9_3);
    az += mu9 * (dz * invD3 - p9z * invR9_3);
  }
  return [ax, ay, az];
}

function rk4CloseStep(st, off, p9Start, mu9, dtTotal, nSub) {
  // Advance a local copy of P9 + particle with RK4 for accurate close encounter!
  const h = dtTotal / nSub;
  const p9 = new Float64Array(p9Start);
  let x = st[off], y = st[off + 1], z = st[off + 2];
  let vx = st[off + 3], vy = st[off + 4], vz = st[off + 5];
  for (let s = 0; s < nSub; s++) {
    const p9Half = new Float64Array(p9);
    keplerDriftInPlace(p9Half, 0, MU_IN + mu9, 0.5 * h);
    const p9End = new Float64Array(p9);
    keplerDriftInPlace(p9End, 0, MU_IN + mu9, h);

    const a1 = fullAccelParticle(x, y, z, p9[0], p9[1], p9[2], mu9);
    const x2 = x + 0.5 * h * vx, y2 = y + 0.5 * h * vy, z2 = z + 0.5 * h * vz;
    const vx2 = vx + 0.5 * h * a1[0], vy2 = vy + 0.5 * h * a1[1], vz2 = vz + 0.5 * h * a1[2];
    const a2 = fullAccelParticle(x2, y2, z2, p9Half[0], p9Half[1], p9Half[2], mu9);

    const x3 = x + 0.5 * h * vx2, y3 = y + 0.5 * h * vy2, z3 = z + 0.5 * h * vz2;
    const vx3 = vx + 0.5 * h * a2[0], vy3 = vy + 0.5 * h * a2[1], vz3 = vz + 0.5 * h * a2[2];
    const a3 = fullAccelParticle(x3, y3, z3, p9Half[0], p9Half[1], p9Half[2], mu9);

    const x4 = x + h * vx3, y4 = y + h * vy3, z4 = z + h * vz3;
    const vx4 = vx + h * a3[0], vy4 = vy + h * a3[1], vz4 = vz + h * a3[2];
    const a4 = fullAccelParticle(x4, y4, z4, p9End[0], p9End[1], p9End[2], mu9);

    x += (h / 6) * (vx + 2 * vx2 + 2 * vx3 + vx4);
    y += (h / 6) * (vy + 2 * vy2 + 2 * vy3 + vy4);
    z += (h / 6) * (vz + 2 * vz2 + 2 * vz3 + vz4);
    vx += (h / 6) * (a1[0] + 2 * a2[0] + 2 * a3[0] + a4[0]);
    vy += (h / 6) * (a1[1] + 2 * a2[1] + 2 * a3[1] + a4[1]);
    vz += (h / 6) * (a1[2] + 2 * a2[2] + 2 * a3[2] + a4[2]);
    p9.set(p9End);
  }
  st[off] = x; st[off + 1] = y; st[off + 2] = z;
  st[off + 3] = vx; st[off + 4] = vy; st[off + 5] = vz;
}

// ======================== SINGLE SIMULATION RUNNER ========================
export function runSimulation(job) {
  const { id, p9Cfg, particles, tEndMyr, dtYr } = job;
  const nP = particles.length;
  const st = new Float64Array(nP * 6);
  const alive = new Uint8Array(nP).fill(1);
  const minQ = new Float64Array(nP);
  const maxQ = new Float64Array(nP);
  const maxA = new Float64Array(nP);
  const minA = new Float64Array(nP);
  const deathMyr = new Float64Array(nP).fill(-1);
  const deathReason = new Array(nP).fill("SURVIVED");
  const initE = new Float64Array(nP);
  const initPole = [];

  for (let i = 0; i < nP; i++) {
    const s = particles[i].state0; // barycentric, invariable frame (built in main thread)
    st.set(s, i * 6);
    const el0 = stateToElements(s[0], s[1], s[2], s[3], s[4], s[5], MU_IN);
    minQ[i] = el0.q; maxQ[i] = el0.q;
    minA[i] = el0.a; maxA[i] = el0.a;
    initE[i] = energyKJ2(st, i * 6, MU_IN);
    initPole.push(unitPole(st, i * 6));
  }

  const mu9 = p9Cfg.mEarth > 0 ? MU_SUN * p9Cfg.mEarth * M_EARTH_IN_MSUN : 0;
  const p9 = new Float64Array(6);
  let p9E0 = 0;
  if (mu9 > 0) {
    // P9 elements are given w.r.t. the J2000 ecliptic -> rotate into the invariable integration frame
    const om9 = ((p9Cfg.varpi - p9Cfg.Om) % 360 + 360) % 360;
    p9.set(rotState(elementsToState(p9Cfg.a, p9Cfg.e, p9Cfg.inc, p9Cfg.Om, om9, p9Cfg.M, MU_IN + mu9), eclToInv));
    p9E0 = energyKJ2(p9, 0, MU_IN + mu9);
  }

  const totalSteps = Math.round((tEndMyr * 1e6) / dtYr);
  const checkEvery = Math.max(1, Math.round(50000 / dtYr)); // inspect every 50 kyr
  const halfDt = 0.5 * dtYr;
  const p9Snap = new Float64Array(6);
  let closeEncounters = 0;

  // Kick-Drift-Kick (KDK) Wisdom-Holman Symplectic Loop -> ONLY 1 Kepler drift per step (2x faster, zero-alloc!)
  const p9Start = new Float64Array(6);
  const didClose = new Uint8Array(nP);
  for (let step = 1; step <= totalSteps; step++) {
    if (mu9 > 0) p9Start.set(p9);

    if (mu9 > 0) kickP9J2(p9, halfDt);
    for (let i = 0; i < nP; i++) {
      if (!alive[i]) continue;
      didClose[i] = 0;
      const off = i * 6;
      if (mu9 > 0) {
        // Minimum separation along the step: closest approach of the linearised relative motion over [0, dt]
        // (cheap; catches fast flybys that start and end > 40 AU apart).
        const dx = st[off] - p9Start[0], dy = st[off + 1] - p9Start[1], dz = st[off + 2] - p9Start[2];
        const dvx = st[off + 3] - p9Start[3], dvy = st[off + 4] - p9Start[4], dvz = st[off + 5] - p9Start[5];
        const dv2 = dvx * dvx + dvy * dvy + dvz * dvz;
        const tc = dv2 > 0 ? Math.max(0, Math.min(dtYr, -(dx * dvx + dy * dvy + dz * dvz) / dv2)) : 0;
        const ex = dx + dvx * tc, ey = dy + dvy * tc, ez = dz + dvz * tc;
        const d2 = Math.min(dx * dx + dy * dy + dz * dz, ex * ex + ey * ey + ez * ez);
        if (d2 < 1600) { // d_min < 40 AU
          didClose[i] = 1;
          closeEncounters++;
          const nSub = d2 < 64 ? 64 : 20;
          rk4CloseStep(st, off, p9Start, mu9, dtYr, nSub);
          continue;
        }
      }
      kickSingle(st, off, p9Start, mu9, halfDt);
      keplerDriftInPlace(st, off, MU_IN, dtYr);
    }

    if (mu9 > 0) {
      keplerDriftInPlace(p9, 0, MU_IN + mu9, dtYr);
      kickP9J2(p9, halfDt);
    }

    for (let i = 0; i < nP; i++) {
      if (!alive[i] || didClose[i]) continue;
      kickSingle(st, i * 6, p9, mu9, halfDt);
    }

    if (step % checkEvery === 0 || step === totalSteps) {
      const tMyr = (step * dtYr) / 1e6;
      for (let i = 0; i < nP; i++) {
        if (!alive[i]) continue;
        const off = i * 6;
        const el = stateToElements(st[off], st[off + 1], st[off + 2], st[off + 3], st[off + 4], st[off + 5], MU_IN);
        if (el.q < minQ[i]) minQ[i] = el.q;
        if (el.q > maxQ[i]) maxQ[i] = el.q;
        if (el.a > 0 && el.a < minA[i]) minA[i] = el.a;
        if (el.a > maxA[i]) maxA[i] = el.a;

        if (!Number.isFinite(el.a) || el.e >= 0.995 || el.a < 0 || el.a > 4000) {
          alive[i] = 0; deathMyr[i] = +tMyr.toFixed(2); deathReason[i] = "EJECTED";
        } else if (el.q < 32.0) {
          // Entered Neptune's strong scattering zone (a_N = 30.05 AU + ~2 AU chaos boundary)
          alive[i] = 0; deathMyr[i] = +tMyr.toFixed(2); deathReason[i] = "NEPTUNE_CROSS";
        }
      }
    }
  }

  // Final diagnostics
  const results = [];
  let maxRelDE = 0;
  let realSurvived = 0, realTotal = 0;
  let of201Alive = false, kq14Alive = false, rr205Alive = false, sednaAlive = false;
  const synInit = [], synFinal = [], synAlive = [];

  for (let i = 0; i < nP; i++) {
    const p = particles[i];
    const off = i * 6;
    // Report elements w.r.t. the J2000 ecliptic (barycentric)
    const sE = rotState(Array.from(st.subarray(off, off + 6)), invToEcl);
    const el = stateToElements(sE[0], sE[1], sE[2], sE[3], sE[4], sE[5], MU_IN);
    const relDE = Math.abs((energyKJ2(st, off, MU_IN) - initE[i]) / initE[i]);
    if (p.isReal && relDE > maxRelDE) maxRelDE = relDE;
    if (p.isReal) {
      realTotal++;
      if (alive[i]) realSurvived++;
      if (p.name === "2017 OF201") of201Alive = alive[i] === 1;
      if (p.name === "2023 KQ14") kq14Alive = alive[i] === 1;
      if (p.name === "2021 RR205") rr205Alive = alive[i] === 1;
      if (p.name === "(90377) Sedna") sednaAlive = alive[i] === 1;
    } else {
      synInit.push(initPole[i]);
      synFinal.push(unitPole(st, off));
      synAlive.push(alive[i]);
    }
    if (p.isReal) {
      results.push({
        name: p.name,
        alive: alive[i] === 1,
        deathMyr: deathMyr[i],
        reason: deathReason[i],
        a0: +p.a.toFixed(1),
        aEnd: Number.isFinite(el.a) ? +el.a.toFixed(1) : -1,
        q0: +p.q.toFixed(1),
        qMin: +minQ[i].toFixed(1),
        qEnd: +el.q.toFixed(1),
        incEnd: +el.inc.toFixed(1),
        varpi0: +(((p.Om + p.om) % 360 + 360) % 360).toFixed(1),
        varpiEnd: +el.varpi.toFixed(1),
      });
    }
  }

  const warp = poleWarpDeg(synInit, synFinal, synAlive);

  return {
    id,
    p9Cfg,
    tEndMyr,
    realSurvived,
    realTotal,
    of201Alive,
    kq14Alive,
    rr205Alive,
    sednaAlive,
    allCoreSurvive: realSurvived === realTotal,
    closeEncounters,
    // Relative change of E = v^2/2 - mu/r + Phi_J2 (real particles). A true conservation check only when energyConserved.
    energyConserved: mu9 === 0,
    maxRelDE,
    p9RelDE: mu9 > 0 ? Math.abs((energyKJ2(p9, 0, MU_IN + mu9) - p9E0) / p9E0) : 0, // P9 itself: Kepler+J2, conserved
    synSurvived: warp.n,
    synPoleWarp: +warp.warpDeg.toFixed(2), // deg, tilt change of survivors' mean pole w.r.t. the invariable pole
    synPoleTiltFinal: +warp.tiltFinalDeg.toFixed(2),
    synPoleNode: +warp.nodeFinalDeg.toFixed(1), // node of the survivors' mean pole in the invariable frame
    particles: results,
  };
}

// ======================== WORKER THREAD ENTRY ========================
if (!isMainThread) {
  const out = [];
  for (const job of workerData.jobs) {
    const res = runSimulation(job);
    out.push(res);
    parentPort.postMessage({ type: "progress", id: job.id });
  }
  parentPort.postMessage({ type: "done", out });
  process.exit(0);
}

// ======================== MAIN THREAD ORCHESTRATOR ========================
function loadRealETNOs() {
  const txt = fs.readFileSync(path.join(__dirname, "data", "mpc_distant.txt"), "utf8");
  const targetNames = [
    "(90377) Sedna",
    "2012 VP113",
    "(541132) Leleakuhonua",
    "2023 KQ14",
    "2021 RR205",
    "2017 OF201",
    "2013 SY99",
    "(474640) Alicanto",
  ];
  const found = [];
  for (const line of txt.split(/\r?\n/)) {
    if (line.length < 166) continue;
    const name = line.slice(166, 194).trim();
    if (!targetNames.includes(name)) continue;
    const M = parseFloat(line.slice(26, 35));
    const om = parseFloat(line.slice(37, 46));
    const Om = parseFloat(line.slice(48, 57));
    const inc = parseFloat(line.slice(59, 68));
    const e = parseFloat(line.slice(70, 79));
    const a = parseFloat(line.slice(92, 103));
    const epochYr = unpackMpcEpoch(line.slice(20, 25));
    // Heliocentric ecliptic osculating state (mu = Sun) -> barycentric (+ Sun's offset at the epoch) -> invariable frame
    const helio = elementsToState(a, e, inc, Om, om, M, MU_SUN);
    const sun = sunBarycentricState(epochYr);
    const state0 = rotState(helio.map((v, k) => v + sun[k]), eclToInv);
    found.push({ name, a, e, q: a * (1 - e), inc, Om, om, M, epochYr, state0, isReal: true });
  }
  return found;
}

// 12 synthetic detached test particles (a=350, q=55, i=12 deg w.r.t. the INVARIABLE plane, nodes 30 deg apart) —
// a uniform-node ring (NOT isotropic) whose mean pole starts on the invariable pole; used to measure induced pole warp.
function buildSyntheticRing() {
  const syn = [];
  for (let k = 0; k < 12; k++) {
    const Om = k * 30;
    const om = (k * 97) % 360;
    const a = 350, q = 55, e = 1 - q / a;
    const M = (k * 53) % 360;
    syn.push({ name: `SYN_${k}`, a, e, q, inc: 12.0, Om, om, M, state0: elementsToState(a, e, 12.0, Om, om, M, MU_IN), isReal: false });
  }
  return syn;
}

function eclToEq(lonDeg, latDeg) {
  const l = lonDeg * DEG, b = latDeg * DEG, eps = 23.439291 * DEG;
  const xe = Math.cos(b) * Math.cos(l), ye = Math.cos(b) * Math.sin(l), ze = Math.sin(b);
  const x = xe, y = ye * Math.cos(eps) - ze * Math.sin(eps), z = ye * Math.sin(eps) + ze * Math.cos(eps);
  return { ra: ((Math.atan2(y, x) * RAD) % 360 + 360) % 360, dec: Math.asin(Math.max(-1, Math.min(1, z))) * RAD };
}

async function runPool(jobs, nWorkers) {
  const buckets = Array.from({ length: Math.min(nWorkers, jobs.length) }, () => []);
  jobs.forEach((j, idx) => buckets[idx % buckets.length].push(j));
  let doneCount = 0;
  const tStart = Date.now();
  const promises = buckets.map(
    (chunk) =>
      new Promise((resolve, reject) => {
        const w = new Worker(__filename, { workerData: { jobs: chunk } });
        w.on("message", (msg) => {
          if (msg.type === "progress") {
            doneCount++;
            if (doneCount % 15 === 0 || doneCount === jobs.length) {
              console.log(`  Progress: ${doneCount}/${jobs.length} simulations done (${((Date.now() - tStart) / 1000).toFixed(1)}s)...`);
            }
          } else if (msg.type === "done") {
            resolve(msg.out);
          }
        });
        w.on("error", reject);
      })
  );
  const parts = await Promise.all(promises);
  return parts.flat();
}

async function main() {
  const t0 = Date.now();
  const realETNOs = loadRealETNOs();
  const synRing = buildSyntheticRing();
  const allParticles = [...realETNOs, ...synRing];
  const nWorkers = Math.max(2, Math.min(12, os.cpus().length - 2));

  console.log(`=== NOX / PLANET 9 3D SYMPLECTIC N-BODY CONSTRAINT ENGINE ===`);
  console.log(`Loaded ${realETNOs.length} flagship real ETNOs from live MPC Distant.txt + ${synRing.length} synthetic pole-probe particles.`);
  console.log(`Using ${nWorkers} parallel worker threads (Wisdom-Holman DKD + exact J2 S2=${S2_GIANTS.toFixed(5)} AU² + RK4 close-encounter sub-stepper).\n`);
  for (const p of realETNOs) {
    const vp = ((p.Om + p.om) % 360 + 360) % 360;
    console.log(`  • ${p.name.padEnd(22)} a=${p.a.toFixed(0).padStart(4)} AU  q=${p.q.toFixed(1).padStart(4)} AU  i=${p.inc.toFixed(1).padStart(4)}°  Ω=${p.Om.toFixed(0).padStart(3)}°  ϖ=${vp.toFixed(0).padStart(3)}°`);
  }

  // ---- PHASE 1: NULL CONTROL (m_P9 = 0, 100 Myr) + CANONICAL BB21/BB24 BENCHMARKS (4 phases x 100 Myr) ----
  const benchJobs = [
    { id: "NULL_NO_P9", p9Cfg: { mEarth: 0, a: 500, e: 0.25, inc: 16, Om: 97, varpi: 247, M: 180 }, particles: allParticles, tEndMyr: 100, dtYr: 20 },
    // BB21 best-fit (Batygin & Brown 2021): m=6.2 M_earth, a=380 AU, e=0.20, i=16, Om=97, varpi=247
    ...[0, 90, 180, 270].map((M) => ({
      id: `BB21_a380_e020_M${M}`, p9Cfg: { mEarth: 6.2, a: 380, e: 0.20, inc: 16, Om: 97, varpi: 247, M }, particles: allParticles, tEndMyr: 100, dtYr: 20
    })),
    // BB24 updated (Brown & Batygin 2024): m=5.0 M_earth, a=500 AU, e=0.25, i=16, Om=97, varpi=247
    ...[0, 90, 180, 270].map((M) => ({
      id: `BB24_a500_e025_M${M}`, p9Cfg: { mEarth: 5.0, a: 500, e: 0.25, inc: 16, Om: 97, varpi: 247, M }, particles: allParticles, tEndMyr: 100, dtYr: 20
    })),
    // Distant P9: m=5.0 M_earth, a=700 AU, e=0.35, i=16, Om=97, varpi=247
    ...[0, 180].map((M) => ({
      id: `DIST_a700_e035_M${M}`, p9Cfg: { mEarth: 5.0, a: 700, e: 0.35, inc: 16, Om: 97, varpi: 247, M }, particles: allParticles, tEndMyr: 100, dtYr: 20
    })),
  ];

  // ---- PHASE 2: 2D (a_P9, e_P9) SURVIVAL & POLE-WARP GRID (6 a x 5 e x 2 phases = 60 runs x 100 Myr) ----
  const aVals = [300, 380, 460, 560, 680, 820];
  const eVals = [0.15, 0.25, 0.35, 0.45, 0.55];
  const aeJobs = [];
  for (const a of aVals) {
    for (const e of eVals) {
      for (const M of [60, 180]) {
        aeJobs.push({
          id: `AE_a${a}_e${Math.round(e * 100)}_M${M}`,
          p9Cfg: { mEarth: 5.0, a, e, inc: 16, Om: 97, varpi: 247, M },
          particles: allParticles,
          tEndMyr: 100,
          dtYr: 25,
        });
      }
    }
  }

  // ---- PHASE 3: 2D (varpi_P9, a_P9) ORIENTATION SWEEP (12 varpi x 3 a = 36 runs x 100 Myr) ----
  // Tests whether rotating Planet 9's perihelion longitude rescues 2017 OF201 & 2023 KQ14!
  const vpVals = [0, 30, 60, 90, 120, 150, 180, 210, 240, 270, 300, 330];
  const vpAVals = [380, 500, 650];
  const vpJobs = [];
  for (const a of vpAVals) {
    for (const varpi of vpVals) {
      vpJobs.push({
        id: `VP_a${a}_vp${varpi}`,
        p9Cfg: { mEarth: 5.0, a, e: 0.25, inc: 16, Om: 97, varpi, M: 180 },
        particles: allParticles,
        tEndMyr: 100,
        dtYr: 25,
      });
    }
  }

  // ---- PHASE 4: MASS & INCLINATION SWEEP AT a=500, e=0.25 (m in [2,3.5,5,7,10] x i in [10,16,24] = 15 runs) ----
  const miJobs = [];
  for (const mEarth of [2.0, 3.5, 5.0, 7.0, 10.0]) {
    for (const inc of [10, 16, 24]) {
      miJobs.push({
        id: `MI_m${mEarth}_i${inc}`,
        p9Cfg: { mEarth, a: 500, e: 0.25, inc, Om: 97, varpi: 247, M: 180 },
        particles: allParticles,
        tEndMyr: 100,
        dtYr: 25,
      });
    }
  }

  const allJobs = [...benchJobs, ...aeJobs, ...vpJobs, ...miJobs];
  console.log(`\nLaunching ${allJobs.length} runs × 100 Myr (cumulative ${(allJobs.length * 100 / 1000).toFixed(1)} Gyr particle-time; each run spans 100 Myr)...`);
  const allRes = await runPool(allJobs, nWorkers);
  const byId = new Map(allRes.map((r) => [r.id, r]));
  console.log(`Completed all ${allRes.length} simulations in ${((Date.now() - t0) / 1000).toFixed(1)}s!\n`);

  // ---- REPORT PHASE 1: NULL + BENCHMARKS ----
  const nullR = byId.get("NULL_NO_P9");
  console.log(`=== 1. NULL CONTROL (m_P9 = 0, 100 Myr, Pure Giant-Planet J2) ===`);
  console.log(`  Survived: ${nullR.realSurvived}/${nullR.realTotal} | Max |ΔE/E| (Kepler+J2 Hamiltonian, conserved) = ${nullR.maxRelDE.toExponential(2)} | Syn pole warp = ${nullR.synPoleWarp}°`);
  for (const p of nullR.particles) {
    const dVp = (((p.varpiEnd - p.varpi0 + 540) % 360) - 180).toFixed(1);
    console.log(`    ${p.name.padEnd(22)} a: ${p.a0} -> ${p.aEnd} | q: ${p.q0} -> ${p.qEnd} (min ${p.qMin}) | Δϖ=${dVp}° | ${p.reason}`);
  }

  console.log(`\n=== 2. CANONICAL PLANET 9 BENCHMARKS (100 Myr) ===`);
  for (const b of benchJobs.slice(1)) {
    const r = byId.get(b.id);
    const dead = r.particles.filter((p) => !p.alive).map((p) => `${p.name}(${p.reason}@${p.deathMyr}Myr)`).join(", ") || "NONE";
    console.log(`  ${b.id.padEnd(24)} Surv=${r.realSurvived}/${r.realTotal} | OF201=${r.of201Alive ? "OK" : "DEAD"} KQ14=${r.kq14Alive ? "OK" : "DEAD"} RR205=${r.rr205Alive ? "OK" : "DEAD"} | PoleWarp=${r.synPoleWarp.toFixed(1)}° | P9 |ΔE/E|=${r.p9RelDE.toExponential(1)} | Dead: ${dead}`);
  }

  // ---- REPORT PHASE 2: (a_P9, e_P9) GRID SUMMARY ----
  console.log(`\n=== 3. 2D (a_P9, e_P9) SURVIVAL & POLE-WARP MAP (m=5 M⊕, i=16°, Ω=97°, ϖ=247°, avg of 2 phases) ===`);
  const aeGrid = [];
  for (const a of aVals) {
    const rowStr = [];
    for (const e of eVals) {
      const r1 = byId.get(`AE_a${a}_e${Math.round(e * 100)}_M60`);
      const r2 = byId.get(`AE_a${a}_e${Math.round(e * 100)}_M180`);
      const survFrac = (r1.realSurvived + r2.realSurvived) / (2 * r1.realTotal);
      const ofSurv = (r1.of201Alive ? 0.5 : 0) + (r2.of201Alive ? 0.5 : 0);
      const kqSurv = (r1.kq14Alive ? 0.5 : 0) + (r2.kq14Alive ? 0.5 : 0);
      const rrSurv = (r1.rr205Alive ? 0.5 : 0) + (r2.rr205Alive ? 0.5 : 0);
      const poleWarp = 0.5 * (r1.synPoleWarp + r2.synPoleWarp);
      const qP9 = a * (1 - e), QP9 = a * (1 + e);
      // ASSUMPTION (not computed from data): H_V = -6.28 for R = 2.8 R_earth, p_V = 0.45. Approximate V-band magnitude of 5 M_earth ice giant (R~2.8 R_earth, albedo~0.4) at aphelion Q_P9:
      // H_V ~ -2.5 log10(0.4 * (2.8 * 4.263e-5)^2) ~ 15.8 -> V ~ 15.8 + 5 log10(Q_P9^2 / 100? Exact: V = H + 5 log10(r * Delta), H ≈ 10.6 for R=2.8 R_earth, p=0.45!)
      // Wait: exact H_V formula: D_km = 1329 / sqrt(p_v) * 10^(-0.2 H_V) -> for R=2.8 R_earth => D = 35,678 km, p_v = 0.45 => H_V = -5 log10(35678 * sqrt(0.45) / 1329) = -5 log10(18.0) = -6.28!
      // Wait: check Uranus: D=50,724 km, p_v=0.51, H_V = -7.19! At 19.2 AU, V = -7.19 + 10 log10(19.2) = 5.64! YES!!
      // So for 5 M_earth (R=2.8 R_earth, D=35,700 km, p_v=0.45): H_V = -6.28; V(r) = -6.28 + 10 * log10(r)!
      const vAph = -6.28 + 10 * Math.log10(QP9);
      const vMean = -6.28 + 10 * Math.log10(a);
      const cell = { a, e, qP9: +qP9.toFixed(0), QP9: +QP9.toFixed(0), vMean: +vMean.toFixed(1), vAph: +vAph.toFixed(1), survFrac: +survFrac.toFixed(3), ofSurv, kqSurv, rrSurv, poleWarp: +poleWarp.toFixed(1), runs: [r1, r2] };
      aeGrid.push(cell);
      rowStr.push(`e=${e.toFixed(2)}: ${(survFrac * 100).toFixed(0).padStart(3)}%(OF:${ofSurv},KQ:${kqSurv},w:${poleWarp.toFixed(1)}°)`);
    }
    console.log(`  a=${String(a).padStart(3)} AU | ${rowStr.join(" | ")}`);
  }

  // ---- REPORT PHASE 3: ORIENTATION (varpi_P9) RESCUE TEST ----
  console.log(`\n=== 4. ORIENTATION SWEEP (varpi_P9 = 0°..330°, m=5 M⊕, e=0.25, i=16°, Ω=97°) ===`);
  const vpGrid = [];
  for (const varpi of vpVals) {
    const items = vpAVals.map((a) => byId.get(`VP_a${a}_vp${varpi}`));
    const str = items.map((r) => `a${r.p9Cfg.a}:${r.realSurvived}/${r.realTotal}(OF:${r.of201Alive ? "✓" : "✗"},KQ:${r.kq14Alive ? "✓" : "✗"},w:${r.synPoleWarp.toFixed(1)}°)`).join("  ");
    // Aphelion direction: argument of latitude u = omega + 180 deg (f = 180), omega = varpi - Omega
    const aph = eclLatLonFromElements(16, 97, varpi - 97 + 180);
    const aphLon = +aph.lon.toFixed(1);
    const aphEq = eclToEq(aph.lon, aph.lat);
    console.log(`  ϖ_P9=${String(varpi).padStart(3)}° (Aph λ=${aph.lon.toFixed(0).padStart(3)}° β=${aph.lat.toFixed(1)}° RA=${aphEq.ra.toFixed(0).padStart(3)}° Dec=${aphEq.dec.toFixed(0).padStart(3)}°) | ${str}`);
    for (const r of items) vpGrid.push({ a: r.p9Cfg.a, varpi, aphLon, aphLat: +aph.lat.toFixed(1), aphRa: +aphEq.ra.toFixed(1), aphDec: +aphEq.dec.toFixed(1), surv: r.realSurvived, total: r.realTotal, of201: r.of201Alive, kq14: r.kq14Alive, rr205: r.rr205Alive, synPoleWarp: r.synPoleWarp });
  }

  // ---- REPORT PHASE 4: MASS & INCLINATION ----
  console.log(`\n=== 5. MASS & INCLINATION SENSITIVITY (a=500 AU, e=0.25, Ω=97°, ϖ=247°) ===`);
  const miGrid = [];
  for (const mEarth of [2.0, 3.5, 5.0, 7.0, 10.0]) {
    const items = [10, 16, 24].map((inc) => byId.get(`MI_m${mEarth}_i${inc}`));
    const str = items.map((r) => `i=${r.p9Cfg.inc}°:${r.realSurvived}/${r.realTotal}(OF:${r.of201Alive ? "✓" : "✗"},KQ:${r.kq14Alive ? "✓" : "✗"},w:${r.synPoleWarp.toFixed(1)}°)`).join("  ");
    console.log(`  m=${mEarth.toFixed(1).padStart(4)} M⊕ | ${str}`);
    for (const r of items) miGrid.push({ mEarth, inc: r.p9Cfg.inc, surv: r.realSurvived, total: r.realTotal, of201: r.of201Alive, kq14: r.kq14Alive, synPoleWarp: r.synPoleWarp });
  }

  // ---- IDENTIFY THE "GOLDILOCKS SURVIVAL + POLE-WARP" CORRIDOR ----
  // Criteria: (1) >= 87.5% real ETNO survival (incl. 2017 OF201 & 2023 KQ14), AND (2) pole warp of the synthetic ring >= 3 deg
  const goldilocksAE = aeGrid.filter((c) => c.survFrac >= 0.875 && c.ofSurv >= 0.5 && c.kqSurv >= 0.5 && c.poleWarp >= 3.0);
  const goldilocksVP = vpGrid.filter((c) => c.surv >= 0.875 * c.total && c.of201 && c.kq14 && c.synPoleWarp >= 3.0);
  console.log(`\n=== 6. GOLDILOCKS CORRIDOR (Survives 2017 OF201 + 2023 KQ14 + Sednoids AND induces >=3° Pole Warp) ===`);
  console.log(`  (a,e) cells passing: ${goldilocksAE.length} / ${aeGrid.length}`);
  for (const c of goldilocksAE) {
    console.log(`    ★ a=${c.a} AU, e=${c.e} (q=${c.qP9}, Q=${c.QP9} AU) | Surv=${(c.survFrac * 100).toFixed(0)}% | OF201=${c.ofSurv * 100}% KQ14=${c.kqSurv * 100}% | PoleWarp=${c.poleWarp}° | V_mean=${c.vMean} / V_aph=${c.vAph} mag (assumed H_V)`);
  }
  console.log(`  (a,ϖ) orientations passing: ${goldilocksVP.length} / ${vpGrid.length}`);
  for (const c of goldilocksVP.slice(0, 12)) {
    console.log(`    ★ a=${c.a} AU, ϖ_P9=${c.varpi}° -> Aphelion λ=${c.aphLon}° (RA=${c.aphRa}°, Dec=${c.aphDec}°) | Surv=${c.surv}/${c.total} | PoleWarp=${c.synPoleWarp}°`);
  }

  // Save JSON
  const jsonOut = {
    generatedAt: new Date().toISOString(),
    runtimeSec: +((Date.now() - t0) / 1000).toFixed(1),
    nSimulations: allRes.length,
    integrationNote: `${allRes.length} runs × 100 Myr (cumulative ${(allRes.length * 100 / 1000).toFixed(1)} Gyr particle-time; each run spans 100 Myr)`,
    frame: "barycentric; integrated in the invariable plane (Omega=107.582, i=1.578 deg w.r.t. J2000 ecliptic); reported elements J2000 ecliptic",
    realETNOs: realETNOs.map((p) => ({ name: p.name, a: +p.a.toFixed(1), q: +p.q.toFixed(1), inc: +p.inc.toFixed(1), Om: +p.Om.toFixed(1), varpi: +(((p.Om + p.om) % 360 + 360) % 360).toFixed(1) })),
    nullControl: nullR,
    benchmarks: benchJobs.slice(1).map((b) => byId.get(b.id)),
    aeGrid: aeGrid.map(({ runs, ...rest }) => rest),
    vpGrid,
    miGrid,
    goldilocksAE: goldilocksAE.map(({ runs, ...rest }) => rest),
    goldilocksVP,
  };
  const jsonPath = path.join(__dirname, "results", "nox_nbody_constraints.json");
  fs.writeFileSync(jsonPath, JSON.stringify(jsonOut, null, 2));

  // ==================== GENERATE 4-PANEL SVG REPORT ====================
  const W = 1360, H = 900;
  let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="background:#090f1d;font-family:Segoe UI,Arial,sans-serif">`;
  svg += `<text x="${W / 2}" y="34" text-anchor="middle" fill="#f8fafc" font-size="21" font-weight="bold">NOX / PLANET 9 — 3D SYMPLECTIC N-BODY STABILITY CONSTRAINTS (${allRes.length} runs × 100 Myr each)</text>`;
  svg += `<text x="${W / 2}" y="56" text-anchor="middle" fill="#38bdf8" font-size="13">Testing Survival of Real 2026 MPC Sednoids + 2017 OF201 + 2023 KQ14 &amp; Induced 3D Pole Warp (Wisdom-Holman + Exact J2 + RK4)</text>`;

  // ---- PANEL 1 (TOP LEFT): 2D (a_P9, e_P9) SURVIVAL HEATMAP ----
  const p1x = 22, p1y = 74, p1w = 648, p1h = 382;
  svg += `<rect x="${p1x}" y="${p1y}" width="${p1w}" height="${p1h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p1x + p1w / 2}" y="${p1y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">1. Parameter-Space Survival Map: (a_P9, e_P9) at m=5 M⊕, i=16°, ϖ=247°</text>`;
  svg += `<text x="${p1x + p1w / 2}" y="${p1y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">Cell color = ${realETNOs.length}-ETNO survival % | Labels show Surv%, 2017 OF201 (OF), 2023 KQ14 (KQ), Pole Warp &amp; V_aph</text>`;

  const hx1 = p1x + 74, hy1 = p1y + 62, hw1 = p1w - 100, hh1 = 248;
  const cw = hw1 / aVals.length, ch = hh1 / eVals.length;
  for (let ei = 0; ei < eVals.length; ei++) {
    const e = eVals[ei];
    const yy = hy1 + (eVals.length - 1 - ei) * ch;
    svg += `<text x="${hx1 - 8}" y="${(yy + ch / 2 + 4).toFixed(1)}" text-anchor="end" fill="#cbd5e1" font-size="11">${e.toFixed(2)}</text>`;
    for (let ai = 0; ai < aVals.length; ai++) {
      const a = aVals[ai];
      const xx = hx1 + ai * cw;
      const c = aeGrid.find((x) => x.a === a && x.e === e);
      const isGold = goldilocksAE.some((g) => g.a === a && g.e === e);
      const col = c.survFrac >= 0.93 ? "#15803d" : c.survFrac >= 0.80 ? "#0369a1" : c.survFrac >= 0.65 ? "#b45309" : "#991b1b";
      svg += `<rect x="${(xx + 2).toFixed(1)}" y="${(yy + 2).toFixed(1)}" width="${(cw - 4).toFixed(1)}" height="${(ch - 4).toFixed(1)}" rx="5" fill="${col}" fill-opacity="0.72" stroke="${isGold ? "#facc15" : "#1e293b"}" stroke-width="${isGold ? 2.4 : 1}"/>`;
      svg += `<text x="${(xx + cw / 2).toFixed(1)}" y="${(yy + 18).toFixed(1)}" text-anchor="middle" fill="#f8fafc" font-size="11" font-weight="bold">${Math.round(c.survFrac * 100)}% ${isGold ? "★" : ""}</text>`;
      svg += `<text x="${(xx + cw / 2).toFixed(1)}" y="${(yy + 31).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="9">OF:${c.ofSurv === 1 ? "✓" : c.ofSurv === 0.5 ? "½" : "✗"} KQ:${c.kqSurv === 1 ? "✓" : c.kqSurv === 0.5 ? "½" : "✗"}</text>`;
      svg += `<text x="${(xx + cw / 2).toFixed(1)}" y="${(yy + 43).toFixed(1)}" text-anchor="middle" fill="#bae6fd" font-size="8.5">w=${c.poleWarp}° | V≈${c.vAph}*</text>`;
    }
  }
  for (let ai = 0; ai < aVals.length; ai++) {
    svg += `<text x="${(hx1 + (ai + 0.5) * cw).toFixed(1)}" y="${hy1 + hh1 + 17}" text-anchor="middle" fill="#cbd5e1" font-size="11">${aVals[ai]} AU</text>`;
  }
  svg += `<text x="${hx1 + hw1 / 2}" y="${hy1 + hh1 + 35}" text-anchor="middle" fill="#94a3b8" font-size="11">Planet 9 Semimajor Axis a_P9 (AU)</text>`;
  svg += `<text x="${p1x + 18}" y="${hy1 + hh1 / 2}" text-anchor="middle" fill="#94a3b8" font-size="11" transform="rotate(-90 ${p1x + 18} ${hy1 + hh1 / 2})">Eccentricity e_P9</text>`;
  svg += `<text x="${p1x + p1w / 2}" y="${p1y + 368}" text-anchor="middle" fill="#facc15" font-size="10.5">★ Gold border = Goldilocks zone: ≥87.5% survival (incl. 2017 OF201 &amp; 2023 KQ14) + ≥3° induced pole warp | *V from assumed H_V=-6.28</text>`;

  // ---- PANEL 2 (TOP RIGHT): ORIENTATION SWEEP (varpi_P9 vs SURVIVAL & POLE WARP) ----
  const p2x = 690, p2y = 74, p2w = 648, p2h = 382;
  svg += `<rect x="${p2x}" y="${p2y}" width="${p2w}" height="${p2h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p2x + p2w / 2}" y="${p2y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">2. Perihelion Orientation Sweep (ϖ_P9 = 0°..330°) — Can Rotation Rescue OF201?</text>`;
  svg += `<text x="${p2x + p2w / 2}" y="${p2y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">Survival count (out of ${realETNOs.length} flagship ETNOs) across a_P9 = 380 / 500 / 650 AU (m=5 M⊕, e=0.25, i=16°)</text>`;

  const hx2 = p2x + 76, hy2 = p2y + 68, hw2 = p2w - 100, hh2 = 165;
  const cw2 = hw2 / vpVals.length, ch2 = hh2 / vpAVals.length;
  for (let ai = 0; ai < vpAVals.length; ai++) {
    const a = vpAVals[ai];
    const yy = hy2 + ai * ch2;
    svg += `<text x="${hx2 - 8}" y="${(yy + ch2 / 2 + 4).toFixed(1)}" text-anchor="end" fill="#cbd5e1" font-size="11">${a} AU</text>`;
    for (let vi = 0; vi < vpVals.length; vi++) {
      const vp = vpVals[vi];
      const xx = hx2 + vi * cw2;
      const c = vpGrid.find((x) => x.a === a && x.varpi === vp);
      const bothOk = c.of201 && c.kq14;
      const col = c.surv === c.total ? "#15803d" : c.surv === c.total - 1 ? "#0369a1" : c.surv >= c.total - 3 ? "#b45309" : "#991b1b";
      svg += `<rect x="${(xx + 1.5).toFixed(1)}" y="${(yy + 2).toFixed(1)}" width="${(cw2 - 3).toFixed(1)}" height="${(ch2 - 4).toFixed(1)}" rx="4" fill="${col}" fill-opacity="0.75" stroke="${bothOk && c.surv >= c.total - 1 ? "#facc15" : "#1e293b"}" stroke-width="${bothOk && c.surv >= c.total - 1 ? 2 : 1}"/>`;
      svg += `<text x="${(xx + cw2 / 2).toFixed(1)}" y="${(yy + 22).toFixed(1)}" text-anchor="middle" fill="#f8fafc" font-size="11" font-weight="bold">${c.surv}/${c.total}</text>`;
      svg += `<text x="${(xx + cw2 / 2).toFixed(1)}" y="${(yy + 36).toFixed(1)}" text-anchor="middle" fill="#e2e8f0" font-size="8.5">${c.of201 ? "O✓" : "O✗"}${c.kq14 ? "K✓" : "K✗"}</text>`;
      svg += `<text x="${(xx + cw2 / 2).toFixed(1)}" y="${(yy + 48).toFixed(1)}" text-anchor="middle" fill="#bae6fd" font-size="8">${c.synPoleWarp.toFixed(1)}°</text>`;
    }
  }
  for (let vi = 0; vi < vpVals.length; vi++) {
    const vp = vpVals[vi];
    svg += `<text x="${(hx2 + (vi + 0.5) * cw2).toFixed(1)}" y="${hy2 + hh2 + 15}" text-anchor="middle" fill="#cbd5e1" font-size="9.5">${vp}°</text>`;
    svg += `<text x="${(hx2 + (vi + 0.5) * cw2).toFixed(1)}" y="${hy2 + hh2 + 27}" text-anchor="middle" fill="#38bdf8" font-size="8.5">(${vpGrid.find((g) => g.varpi === vp).aphLon.toFixed(0)}°)</text>`;
  }
  svg += `<text x="${hx2 + hw2 / 2}" y="${hy2 + hh2 + 44}" text-anchor="middle" fill="#94a3b8" font-size="10.5">Planet 9 Perihelion ϖ_P9 (Top) | Corresponding Aphelion λ_aph on Sky (Cyan Bottom)</text>`;

  // Highlight canonical BB21/BB24 column (240 deg)
  const bbColX = hx2 + (8 + 0.5) * cw2;
  svg += `<line x1="${bbColX.toFixed(1)}" y1="${hy2 - 6}" x2="${bbColX.toFixed(1)}" y2="${hy2 + hh2 + 3}" stroke="#f43f5e" stroke-width="1.5" stroke-dasharray="4,3"/>`;

  // Mass & Inclination mini-summary inside bottom of Panel 2
  svg += `<rect x="${p2x + 20}" y="${p2y + 292}" width="${p2w - 40}" height="76" rx="8" fill="#131c31" stroke="#1e293b"/>`;
  svg += `<text x="${p2x + 32}" y="${p2y + 312}" fill="#38bdf8" font-size="11.5" font-weight="bold">MASS &amp; INCLINATION SENSITIVITY (a = 500 AU, e = 0.25, ϖ = 247°):</text>`;
  const mLines = [2.0, 5.0, 10.0].map((m) => {
    const sub = miGrid.filter((x) => x.mEarth === m);
    return `m=${m} M⊕: ` + sub.map((x) => `i=${x.inc}°→${x.surv}/${x.total} (OF:${x.of201 ? "✓" : "✗"}, w=${x.synPoleWarp.toFixed(1)}°)`).join(" | ");
  });
  mLines.forEach((ln, idx) => {
    svg += `<text x="${p2x + 32}" y="${p2y + 331 + idx * 15}" fill="#e2e8f0" font-size="10.2">${ln}</text>`;
  });

  // ---- PANEL 3 (BOTTOM LEFT): INDIVIDUAL ETNO SURVIVAL BAR CHART ACROSS ALL 30 (a,e) MODELS ----
  const p3x = 22, p3y = 472, p3w = 648, p3h = 406;
  svg += `<rect x="${p3x}" y="${p3y}" width="${p3w}" height="${p3h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p3x + p3w / 2}" y="${p3y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">3. Which Real ETNOs Are the Strongest Planet 9 Killers?</text>`;
  svg += `<text x="${p3x + p3w / 2}" y="${p3y + 44}" text-anchor="middle" fill="#94a3b8" font-size="11">100-Myr survival rate of each flagship ETNO across all ${aeGrid.length * 2} (a_P9, e_P9) runs vs Null Control (${nullR.realSurvived}/${nullR.realTotal})</text>`;

  const etnoStats = realETNOs.map((et) => {
    let surv = 0, tot = 0, ej = 0, nep = 0;
    for (const c of aeGrid) {
      for (const r of c.runs) {
        const pr = r.particles.find((x) => x.name === et.name);
        if (!pr) continue;
        tot++;
        if (pr.alive) surv++;
        else if (pr.reason === "EJECTED") ej++;
        else nep++;
      }
    }
    return { name: et.name, a: et.a, q: et.q, varpi: ((et.Om + et.om) % 360 + 360) % 360, rate: surv / tot, ej, nep, tot };
  }).sort((a, b) => a.rate - b.rate);

  const bx0 = p3x + 165, by0 = p3y + 68, bwMax = p3w - 235, rowStep = 36;
  etnoStats.forEach((es, idx) => {
    const yy = by0 + idx * rowStep;
    const pct = es.rate * 100;
    const col = pct < 50 ? "#ef4444" : pct < 80 ? "#f59e0b" : "#22c55e";
    svg += `<text x="${bx0 - 10}" y="${yy + 16}" text-anchor="end" fill="#f8fafc" font-size="11" font-weight="bold">${es.name}</text>`;
    svg += `<text x="${bx0 - 10}" y="${yy + 28}" text-anchor="end" fill="#64748b" font-size="9">a=${es.a.toFixed(0)} q=${es.q.toFixed(0)} ϖ=${es.varpi.toFixed(0)}°</text>`;
    svg += `<rect x="${bx0}" y="${yy + 4}" width="${bwMax}" height="18" rx="4" fill="#1e293b"/>`;
    svg += `<rect x="${bx0}" y="${yy + 4}" width="${(bwMax * es.rate).toFixed(1)}" height="18" rx="4" fill="${col}" fill-opacity="0.85"/>`;
    svg += `<text x="${bx0 + bwMax + 8}" y="${yy + 17}" fill="#e2e8f0" font-size="10.5" font-weight="bold">${pct.toFixed(0)}%</text>`;
    if (es.ej + es.nep > 0) {
      svg += `<text x="${bx0 + 6}" y="${yy + 16.5}" fill="#0f172a" font-size="9" font-weight="bold">${es.nep} Nep / ${es.ej} Ej</text>`;
    }
  });
  svg += `<text x="${p3x + p3w / 2}" y="${p3y + 382}" text-anchor="middle" fill="#94a3b8" font-size="10.5">Null Control (m_P9 = 0, 100 Myr): ${nullR.realSurvived}/${nullR.realTotal} survive (${Math.round((100 * nullR.realSurvived) / nullR.realTotal)}%), max |ΔE/E| (Kepler+J2 Hamiltonian) = ${nullR.maxRelDE.toExponential(1)}</text>`;

  // ---- PANEL 4 (BOTTOM RIGHT): SCIENTIFIC SYNTHESIS & NARROWED SEARCH IMPLICATIONS ----
  const p4x = 690, p4y = 472, p4w = 648, p4h = 406;
  svg += `<rect x="${p4x}" y="${p4y}" width="${p4w}" height="${p4h}" rx="12" fill="#0f172a" stroke="#1e293b" stroke-width="1.5"/>`;
  svg += `<text x="${p4x + p4w / 2}" y="${p4y + 26}" text-anchor="middle" fill="#f8fafc" font-size="14.5" font-weight="bold">4. Scientific Verdict: Narrowed Nox Parameter Space &amp; Observability</text>`;

  const bb21AvgSurv = [0, 90, 180, 270].reduce((s, M) => s + byId.get(`BB21_a380_e020_M${M}`).realSurvived, 0) / 4;
  const bb21OfSurv = [0, 90, 180, 270].filter((M) => byId.get(`BB21_a380_e020_M${M}`).of201Alive).length;
  const bb24AvgSurv = [0, 90, 180, 270].reduce((s, M) => s + byId.get(`BB24_a500_e025_M${M}`).realSurvived, 0) / 4;
  const bb24OfSurv = [0, 90, 180, 270].filter((M) => byId.get(`BB24_a500_e025_M${M}`).of201Alive).length;

  const goldSummary = goldilocksAE.length > 0
    ? goldilocksAE.map((g) => `a=${g.a},e=${g.e}(V≈${g.vAph})`).slice(0, 5).join("; ")
    : "NONE at ϖ=247°";
  // OF201 survival vs a_P9 (averaged over e and phases) — computed, replaces the former hardcoded trade-off text
  const ofByA = aVals.map((a) => {
    const cells = aeGrid.filter((c) => c.a === a);
    return `${a}:${Math.round((100 * cells.reduce((t, c) => t + c.ofSurv, 0)) / cells.length)}%`;
  }).join(" ");
  const warpByA = aVals.map((a) => {
    const cells = aeGrid.filter((c) => c.a === a);
    return `${a}:${(cells.reduce((t, c) => t + c.poleWarp, 0) / cells.length).toFixed(1)}°`;
  }).join(" ");
  const goldQ = goldilocksAE.map((g) => g.QP9), goldV = goldilocksAE.map((g) => g.vAph), goldA = goldilocksAE.map((g) => g.a);
  const goldRange = goldilocksAE.length > 0
    ? `a ≈ ${Math.min(...goldA)}–${Math.max(...goldA)} AU, Q ≈ ${Math.min(...goldQ)}–${Math.max(...goldQ)} AU -> V_aph ≈ ${Math.min(...goldV)}–${Math.max(...goldV)} mag (assumed H_V=-6.28)`
    : "no (a,e) cell passes the corridor criteria";

  const cards = [
    {
      title: "A. CANONICAL BB21 (a=380 AU, m=6.2 M⊕) vs BB24 (a=500 AU, m=5 M⊕)",
      col: "#f43f5e",
      lines: [
        `• BB21 (a=380, e=0.20, 6.2 M⊕): avg survival ${bb21AvgSurv.toFixed(1)}/8 | 2017 OF201 survives ${bb21OfSurv}/4 phases`,
        `• BB24 (a=500, e=0.25, 5.0 M⊕): avg survival ${bb24AvgSurv.toFixed(1)}/8 | 2017 OF201 survives ${bb24OfSurv}/4 phases`,
        `• Strongest killers: ${etnoStats[0].name} (${Math.round(etnoStats[0].rate * 100)}%) & ${etnoStats[1].name} (${Math.round(etnoStats[1].rate * 100)}%)`,
      ],
    },
    {
      title: "B. SURVIVING GOLDILOCKS WINDOW (High Survival + ≥3° Pole Warp)",
      col: "#facc15",
      lines: [
        `• Passing (a,e) cells at ϖ=247°: ${goldilocksAE.length}/${aeGrid.length} -> ${goldSummary}`,
        `• Passing (a,ϖ) orientations: ${goldilocksVP.length}/${vpGrid.length} (best ϖ_P9 clusters shown in Panel 2)`,
        `• OF201 survival by a_P9: ${ofByA}`,
        `• Mean pole warp by a_P9: ${warpByA}`,
      ],
    },
    {
      title: "C. DIRECT OBSERVATIONAL CONSEQUENCES FOR RUBIN / DECAM",
      col: "#38bdf8",
      lines: [
        `• Corridor cells: ${goldRange}`,
        `• Compare with survey depths (external, not computed here): ZTF ~20.5, PS1 ~21.5, Rubin single-visit ~24.5 mag`,
      ],
    },
  ];

  let cy4 = p4y + 52;
  for (const card of cards) {
    svg += `<rect x="${p4x + 20}" y="${cy4}" width="${p4w - 40}" height="104" rx="8" fill="#131c31" stroke="${card.col}" stroke-opacity="0.45"/>`;
    svg += `<text x="${p4x + 34}" y="${cy4 + 22}" fill="${card.col}" font-size="11.5" font-weight="bold">${card.title}</text>`;
    card.lines.forEach((ln, idx) => {
      svg += `<text x="${p4x + 34}" y="${cy4 + 44 + idx * 19}" fill="#e2e8f0" font-size="10.8">${ln}</text>`;
    });
    cy4 += 116;
  }

  svg += `</svg>`;
  const svgPath = path.join(__dirname, "results", "nox_nbody_constraints.svg");
  fs.writeFileSync(svgPath, svg);
  console.log(`\nSaved N-body JSON -> ${jsonPath}`);
  console.log(`Saved N-body SVG  -> ${svgPath}`);
}

if (isMainThread && process.argv[1] && path.resolve(process.argv[1]) === __filename) main();
