// Fast self-checks for the simulation fixes (no network, no data files, < 1 s).
// Run: node test_sim_fixes.mjs
import assert from "node:assert/strict";
import os from "node:os";

process.env.PLANET9_OUT_DIR = os.tmpdir(); // option_b creates OUT_DIR on import; keep results/ untouched
const { parseFITS } = await import("./option_b_shift_and_stack.mjs");
const { eclToInv, invToEcl, INV_OMEGA_DEG, INV_INC_DEG, poleWarpDeg, eclLatLonFromElements } = await import("./nox_nbody_constraints.mjs");

const DEG = Math.PI / 180;
const near = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg}: ${a} vs ${b}`);

// ---- 1. FITS: BITPIX 16 + BZERO/BSCALE + BLANK + PS1 asinh (BSOFTEN/BOFFSET) + "/" inside a quoted string ----
{
  const card = (k, v) => (k.padEnd(8) + (v === undefined ? "" : "= " + v)).padEnd(80);
  const cards = [
    card("SIMPLE", "T".padStart(20)), card("BITPIX", "16".padStart(20)), card("NAXIS", "2".padStart(20)),
    card("NAXIS1", "2".padStart(20)), card("NAXIS2", "2".padStart(20)),
    card("BZERO", "10.0".padStart(20)), card("BSCALE", "0.5".padStart(20)), card("BLANK", "-32768".padStart(20)),
    card("BSOFTEN", "3.0".padStart(20)), card("BOFFSET", "100.0".padStart(20)),
    card("OBJECT", "'a/b c''d' / comment with / slash"), card("END"),
  ];
  const hdr = Buffer.alloc(2880, " ");
  hdr.write(cards.join(""), 0, "ascii");
  const dat = Buffer.alloc(2880, 0);
  [0, 2, -32768, 4].forEach((v, i) => dat.writeInt16BE(v, i * 2));
  const f = parseFITS(Buffer.concat([hdr, dat]));
  assert.equal(f.header.OBJECT, "a/b c'd");
  assert.equal(f.nx, 2);
  assert.ok(f.asinhLinearized);
  const lin = (phys) => 100 + 3 * 2 * Math.sinh((phys * Math.LN10) / 2.5);
  near(f.data[0], lin(10), 1e-9, "pix0");
  near(f.data[1], lin(11), 1e-9, "pix1");
  assert.ok(Number.isNaN(f.data[2]), "BLANK -> NaN");
  near(f.data[3], lin(12), 1e-9, "pix3");

  const bad = Buffer.concat([hdr, dat]);
  bad.write(card("BITPIX", "12".padStart(20)), 80, "ascii");
  assert.throws(() => parseFITS(bad), /unsupported BITPIX/);
  console.log("ok  FITS decode (BITPIX 16, BZERO/BSCALE, BLANK, BSOFTEN/BOFFSET, quoted '/')");
}

// ---- 2. Invariable plane: its pole (ecliptic Omega=107.582, i=1.578) maps to (0,0,1) ----
{
  const i = INV_INC_DEG * DEG, O = INV_OMEGA_DEG * DEG;
  const pole = [Math.sin(i) * Math.sin(O), -Math.sin(i) * Math.cos(O), Math.cos(i)];
  const p = eclToInv(pole);
  near(p[0], 0, 1e-12, "x"); near(p[1], 0, 1e-12, "y"); near(p[2], 1, 1e-12, "z");
  const v = [0.3, -0.5, 0.81], back = invToEcl(eclToInv(v));
  v.forEach((c, k) => near(back[k], c, 1e-12, "round trip"));
  console.log("ok  invariable-plane rotation (pole -> (0,0,1), round trip)");
}

// ---- 3. Pole warp ~0 when particles die without any dynamical change (and under common J2 precession) ----
{
  const inc = 12 * DEG;
  const poleOf = (OmDeg) => [Math.sin(inc) * Math.sin(OmDeg * DEG), -Math.sin(inc) * Math.cos(OmDeg * DEG), Math.cos(inc)];
  const init = Array.from({ length: 12 }, (_, k) => poleOf(k * 30));
  const alive = init.map((_, k) => (k === 1 || k === 2 || k === 3 ? 0 : 1)); // asymmetric deaths
  const w = poleWarpDeg(init, init, alive);
  near(w.warpDeg, 0, 1e-9, "no dynamics");
  assert.ok(w.tiltFinalDeg > 1, "survivors' mean pole IS tilted (old metric would report a warp)");
  const precessed = init.map((_, k) => poleOf(k * 30 + 46)); // rigid nodal precession about the invariable pole
  near(poleWarpDeg(init, precessed, alive).warpDeg, 0, 1e-9, "common precession");
  console.log(`ok  pole-warp metric (deaths only: ${w.warpDeg.toExponential(1)} deg; old mean-pole tilt would be ${w.tiltFinalDeg.toFixed(2)} deg)`);
}

// ---- 4. Ecliptic latitude from the 3D position equals asin(sin i sin u) ----
{
  for (const [i, O, u] of [[16, 97, 0], [16, 97, 33], [16, 97, 250], [40, 10, 123], [89, 300, 77], [5, 200, 359]]) {
    const r = eclLatLonFromElements(i, O, u);
    near(r.lat, Math.asin(Math.sin(i * DEG) * Math.sin(u * DEG)) / DEG, 1e-10, `beta(i=${i},u=${u})`);
  }
  // and the longitude is NOT simply Omega + u for an inclined orbit
  const r = eclLatLonFromElements(40, 10, 123);
  assert.ok(Math.abs(r.lon - 133) > 1, "lon differs from Omega+u");
  console.log("ok  ecliptic latitude from 3D position == asin(sin i sin u)");
}

console.log("ALL TESTS PASSED");
