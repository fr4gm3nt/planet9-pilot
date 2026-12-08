// Offline regression checks for the PS1 pipeline fixes (no network, no data files):
//   node test_ps1_fixes.mjs
import assert from "node:assert/strict";
import {
  parseFITSBuffer, wcsSkyToPixel, wcsPixelToSky, earthHeliocentricEQ, predictSkyPosition,
  crossMatchSkyBoT, calcNHalf, distanceGridForArc, selftestName,
} from "./wild_scan_run.mjs";

// ---------- helpers ----------
function buildFITS(cards, bitpix, values) {
  const card = (k, v) => (k === "END" ? "END" : `${k.padEnd(8)}= ${String(v).padStart(20)}`).padEnd(80).slice(0, 80);
  const all = [["SIMPLE", "T"], ["BITPIX", bitpix], ["NAXIS", 2], ...cards, ["END"]];
  let hdr = all.map(([k, v]) => card(k, v)).join("");
  hdr = hdr.padEnd(Math.ceil(hdr.length / 2880) * 2880);
  const bpp = Math.abs(bitpix) / 8;
  const data = Buffer.alloc(Math.ceil((values.length * bpp) / 2880) * 2880);
  values.forEach((v, i) => {
    if (bitpix === 16) data.writeInt16BE(v, i * 2);
    else if (bitpix === -32) data.writeFloatBE(v, i * 4);
  });
  return Buffer.concat([Buffer.from(hdr, "ascii"), data]);
}
const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, `${msg}: ${a} vs ${b} (tol ${tol})`);
let passed = 0;
const ok = (name) => { passed++; console.log(`ok - ${name}`); };

// ---------- 1. FITS decoding ----------
{
  // BITPIX 16 + BZERO/BSCALE + BLANK, and a quoted string containing '/'
  const buf = buildFITS(
    [["NAXIS1", 2], ["NAXIS2", 2], ["BZERO", 32768], ["BSCALE", 0.5], ["BLANK", -32768], ["OBJECT", "'a/b test'"]],
    16, [-32768, 0, 100, -100],
  );
  const f = parseFITSBuffer(buf);
  assert.equal(f.header.OBJECT, "a/b test");
  assert.ok(Number.isNaN(f.data[0]), "BLANK -> NaN");
  close(f.data[1], 32768, 1e-3, "BZERO");
  close(f.data[2], 32768 + 50, 1e-3, "BZERO+BSCALE*raw");
  close(f.data[3], 32768 - 50, 1e-3, "negative raw");
  ok("FITS BITPIX 16 + BZERO/BSCALE/BLANK + quoted '/'");
}
{
  // PS1 asinh: flux = BOFFSET + BSOFTEN * 2 * sinh(phys * ln10 / 2.5)
  const BSOFTEN = 30.5, BOFFSET = 12.25;
  const phys = [0, 1.5, -2, 7.25];
  const f = parseFITSBuffer(buildFITS([["NAXIS1", 4], ["NAXIS2", 1], ["BSOFTEN", BSOFTEN], ["BOFFSET", BOFFSET]], -32, phys));
  phys.forEach((p, i) => {
    const expect = BOFFSET + BSOFTEN * 2 * Math.sinh((p * Math.LN10) / 2.5);
    close(f.data[i], expect, Math.abs(expect) * 1e-6 + 1e-4, `asinh pixel ${i}`);
  });
  assert.throws(() => parseFITSBuffer(buildFITS([["NAXIS1", 1], ["NAXIS2", 1]], 24, [])), /BITPIX/);
  ok("FITS -32 with BSOFTEN/BOFFSET asinh undone; unsupported BITPIX throws");
}

// ---------- 2. WCS ----------
{
  const s = 0.25 / 3600, th = 0.3;
  const h = { CRVAL1: 85, CRVAL2: 23.35, CRPIX1: 480.5, CRPIX2: 480.5,
    CD1_1: -s * Math.cos(th), CD1_2: s * Math.sin(th), CD2_1: s * Math.sin(th), CD2_2: s * Math.cos(th) };
  const sky = wcsPixelToSky(h, 700.3, 120.8);
  const px = wcsSkyToPixel(h, sky.ra, sky.dec);
  close(px.x, 700.3, 1e-6, "CD roundtrip x");
  close(px.y, 120.8, 1e-6, "CD roundtrip y");
  assert.throws(() => wcsSkyToPixel({ CRVAL1: 85, CRVAL2: 23, CRPIX1: 1, CRPIX2: 1 }, 85, 23), /scale/);
  ok("WCS rotated CDi_j roundtrip; missing scale keyword throws");
}

// ---------- 3. Scan C grid: <= 2 px ----------
const hdr = { CRVAL1: 85, CRVAL2: 23.35, CRPIX1: 480.5, CRPIX2: 480.5, CDELT1: -0.25 / 3600, CDELT2: 0.25 / 3600, PC001001: 1, PC002002: 1 };
const toPx = (p) => wcsSkyToPixel(hdr, p.ra, p.dec);
{
  const mjd0 = 60000;
  for (const spanDays of [11, 45, 105]) {
    for (const D of [130, 300, 700]) {
      const dtYr = spanDays / 365.25;
      const nHalf = calcNHalf(D, dtYr, 2.0);
      const dv = (1.3 * ((2 * Math.PI) / Math.sqrt(D))) / nHalf;
      // Worst case: true velocity half a cell away in both axes from the nearest lattice point.
      const vE = 3 * dv, vN = -2 * dv;
      let maxErr = 0;
      for (let t = 0; t <= spanDays; t += spanDays / 8) {
        const a = toPx(predictSkyPosition(85, 23.35, mjd0, D, vE, vN, mjd0 + t));
        const b = toPx(predictSkyPosition(85, 23.35, mjd0, D, vE + dv / 2, vN + dv / 2, mjd0 + t));
        maxErr = Math.max(maxErr, Math.hypot(a.x - b.x, a.y - b.y));
      }
      assert.ok(maxErr <= 2.0, `velocity grid error ${maxErr.toFixed(3)} px > 2 at D=${D}, span=${spanDays}d (nHalf=${nHalf})`);
      if (spanDays === 105 && D === 130) assert.ok(nHalf > 14, "cap of 14 removed");
    }
  }
  // Distance grid: adjacent distances differ by <= 2 px after removing constant + linear motion (absorbed by x0,y0 and v).
  const mjds = [60000, 60000.02, 60001, 60020, 60044, 60045, 60070, 60105];
  const grid = distanceGridForArc(mjds, 85, 23.35, 130, 750);
  let worst = 0;
  for (let i = 0; i + 1 < grid.length; i++) {
    const d = mjds.map((m) => {
      const a = toPx(predictSkyPosition(85, 23.35, mjds[0], grid[i], 0, 0, m));
      const b = toPx(predictSkyPosition(85, 23.35, mjds[0], grid[i + 1], 0, 0, m));
      return { t: m - mjds[0], x: a.x - b.x, y: a.y - b.y };
    });
    const n = d.length, mt = d.reduce((s, p) => s + p.t, 0) / n, stt = d.reduce((s, p) => s + (p.t - mt) ** 2, 0);
    const res = (k) => { const m = d.reduce((s, p) => s + p[k], 0) / n; const b = d.reduce((s, p) => s + (p.t - mt) * (p[k] - m), 0) / stt; return d.map((p) => p[k] - m - b * (p.t - mt)); };
    const rx = res("x"), ry = res("y");
    worst = Math.max(worst, ...rx.map((v, j) => Math.hypot(v, ry[j])));
  }
  assert.ok(grid.length > 6, "distance grid denser than the old 6 points");
  assert.ok(worst <= 2.0, `adjacent-distance trajectory residual ${worst.toFixed(3)} px > 2`);
  ok(`Scan C grid: velocity step <= 2 px (no cap); ${grid.length} distances, worst adjacent residual ${worst.toFixed(2)} px`);
}

// ---------- 4. SkyBoT failure -> UNVERIFIED ----------
{
  const cand = { ra: 85.0, dec: 23.35, mjdRef: 60000.3 };
  assert.equal(crossMatchSkyBoT(cand, [{ mjd: 60000.3, objects: [], skybotFailed: true }]).status, "UNVERIFIED_QUERY_FAILED");
  assert.equal(crossMatchSkyBoT(cand, []).status, "UNVERIFIED_QUERY_FAILED");
  assert.equal(crossMatchSkyBoT(cand, [{ mjd: 60000.3, objects: [] }]).status, "UNKNOWN_CANDIDATE");
  const known = { name: "X", raDeg: 85.0005, decDeg: 23.35, dRaArcsecHr: 0, dDecArcsecHr: 0 };
  assert.equal(crossMatchSkyBoT(cand, [{ mjd: 60000.3, objects: [known] }]).status, "KNOWN_MPC");
  ok("SkyBoT failed/missing night -> UNVERIFIED_QUERY_FAILED (not UNKNOWN)");
}

// ---------- 5. Earth position, ICRS/J2000 (Meeus Astronomical Algorithms Ex. 26.a) ----------
{
  const e = earthHeliocentricEQ(48908.0);
  const err = Math.hypot(e[0] - 0.9373959, e[1] - 0.3131679, e[2] - 0.1357792);
  assert.ok(err <= 5e-4, `Earth J2000 error ${err} AU`);
  ok(`Earth heliocentric J2000 at MJD 48908.0 within ${err.toExponential(2)} AU of Meeus 26.a`);
}

// ---------- 6. Self-test naming contract ----------
{
  assert.equal(selftestName("wild_scan_results.json"), "wild_scan_results_selftest.json");
  assert.equal(selftestName("X_catalog.json"), "X_selftest_catalog.json");
  assert.equal(selftestName("wild_scan_RA85.000_Dec23.350.json"), "wild_scan_RA85.000_Dec23.350_selftest.json");
  ok("self-test output naming");
}

console.log(`\nAll ${passed} checks passed.`);
