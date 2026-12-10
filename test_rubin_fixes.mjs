#!/usr/bin/env node
// Regression checks for the Rubin linker / follow-up / ledger fixes. No network. Run: node test_rubin_fixes.mjs
import assert from "node:assert/strict";
import {
  earthHelioICRS, observerHelioICRS, isSyntheticTrack, nightKey as rubinNightKey,
  querySkyBoTX05, skybotVetTrack, timeScrambleOrphans,
} from "./rubin_nox_linker.mjs";
import { earthHeliocentricEQ, nightKey, SITE_LON, mfNull, evaluateVerdict } from "./followup_stamps.mjs";
import { countStatuses, summarizeCounts } from "./survey_ledger.mjs";

const AU_KM = 149597870.7;
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
let n = 0;
const ok = (name) => console.log(`ok ${++n} - ${name}`);

// 1) Earth heliocentric position in ICRS/J2000. Reference: Meeus, Astronomical Algorithms, Ex. 26.a
//    (1992 Oct 13.0 TD = MJD 48908.0), Sun geocentric FK5/J2000 X,Y,Z = -0.9373959, -0.3131679, -0.1357792.
//    The of-date (pre-fix) frame is ~1.8e-3 AU off here, so a 5e-4 tolerance catches a regression.
const meeusJ2000 = [0.9373959, 0.3131679, 0.1357792];
assert.ok(dist(earthHelioICRS(48908.0), meeusJ2000) < 5e-4, `rubin earth ${earthHelioICRS(48908.0)}`);
assert.ok(dist(earthHeliocentricEQ(48908.0), meeusJ2000) < 5e-4, `followup earth ${earthHeliocentricEQ(48908.0)}`);
// MJD 60000 (2023-02-25): Sun at ecliptic longitude ~336 deg -> Earth at ~156 deg.
const e60k = earthHelioICRS(60000.0);
assert.ok(e60k[0] < -0.85 && e60k[1] > 0.3 && e60k[2] > 0.13, `earth@60000 ${e60k}`);
ok("Earth heliocentric ICRS/J2000 matches Meeus Ex. 26.a within 5e-4 AU");

// 2) Topocentric X05 offset: |site| ~ geocentric radius at lat -30.2 deg (~6374 km), southern hemisphere z<0.
const s = observerHelioICRS(60000.3).map((v, i) => v - earthHelioICRS(60000.3)[i]);
const rKm = Math.hypot(...s) * AU_KM;
assert.ok(rKm > 6370 && rKm < 6378, `site radius ${rKm} km`);
assert.ok(s[2] < 0, "X05 is in the southern hemisphere");
ok("Rubin X05 topocentric offset applied");

// 3) Synthetic track flag uses `some`.
assert.equal(isSyntheticTrack([{ synthetic: false }, { synthetic: true }, { synthetic: false }]), true);
assert.equal(isSyntheticTrack([{ synthetic: false }, { synthetic: false }]), false);
ok("track with any synthetic point is synthetic");

// 4) SkyBoT failure never reads as 'no known object'.
const realFetch = globalThis.fetch;
let calls = 0;
try {
  globalThis.fetch = async () => { calls++; return new Response("Internal error", { status: 500 }); };
  assert.equal(await querySkyBoTX05(10, 0, 60000), null);
  assert.equal(calls, 2, "one retry after failure");
  globalThis.fetch = async () => { throw new Error("network down"); };
  assert.equal(await querySkyBoTX05(10, 0, 60000, 0.03, 0), null);
  globalThis.fetch = async () => new Response("# Flag: -1\n# Error: bad epoch\n", { status: 200 });
  assert.equal(await querySkyBoTX05(10, 0, 60000, 0.03, 0), null);
  globalThis.fetch = async () => new Response("<html>maintenance</html>", { status: 200 });
  assert.equal(await querySkyBoTX05(10, 0, 60000, 0.03, 0), null);
  globalThis.fetch = async () => new Response("# Flag: 0\n# Ticket: 123\nNo solar system object was found\n", { status: 200 });
  assert.deepEqual(await querySkyBoTX05(10, 0, 60000, 0.03, 0), []);
} finally {
  globalThis.fetch = realFetch;
}
const track = { epochs: [{ ra: 1, dec: 0, mjd: 1 }, { ra: 1, dec: 0, mjd: 2 }, { ra: 1, dec: 0, mjd: 3 }] };
let k = 0;
const oneFails = async () => (++k === 2 ? null : []);
assert.equal((await skybotVetTrack(track, oneFails)).status, "UNVERIFIED_QUERY_FAILED");
assert.equal((await skybotVetTrack(track, async () => [])).status, "TRUE_UNKNOWN_CANDIDATE");
ok("SkyBoT failure -> UNVERIFIED_QUERY_FAILED; genuine empty -> TRUE_UNKNOWN_CANDIDATE");

// 5) Night key: local-noon boundary, not UTC midnight (Chile is UTC-4.7 h).
for (const nk of [(m) => rubinNightKey(m), (m) => nightKey(m, SITE_LON.decam)]) {
  assert.equal(nk(60000.98), nk(60001.05), "23:31 UTC and 01:12 UTC are the same Chilean night");
  assert.equal(nk(60001.05), nk(60001.40), "still the same night before local noon");
  assert.notEqual(nk(60001.05), nk(60001.98), "next evening is a new night");
}
ok("night key splits at local noon");

// 6) Null test scrambling: deterministic, keeps counts and within-night offsets.
const orph = [];
for (let i = 0; i < 6; i++) orph.push({ id: `a${i}`, night: 100 + i * 3, mjd: 100.7 + i * 3 + 0.01 * i });
const sc1 = timeScrambleOrphans(orph, 7), sc2 = timeScrambleOrphans(orph, 7);
assert.deepEqual(sc1, sc2);
assert.deepEqual(sc1.map((o) => o.night).sort(), orph.map((o) => o.night).sort());
sc1.forEach((o, i) => assert.ok(Math.abs((o.mjd - o.night) - (orph[i].mjd - orph[i].night)) < 1e-9));
ok("time-scramble null test is seeded and label-preserving");

// 7) Follow-up: correlated noise is measured, not assumed independent.
let seed = 42;
const rnd = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
const N = 44;
const white = Float32Array.from({ length: N * N }, gauss);
const corr = new Float32Array(N * N);
for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
  let a = 0, c = 0;
  for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
    const xx = x + dx, yy = y + dy;
    if (xx >= 0 && xx < N && yy >= 0 && yy < N) { a += white[yy * N + xx]; c++; }
  }
  corr[y * N + x] = a / Math.sqrt(c); // unit pixel variance, but correlated
}
const nW = mfNull(white, N, N), nC = mfNull(corr, N, N);
assert.ok(nW.n >= 10 && nC.n >= 10, "enough off-source positions");
assert.ok(nC.sigma > 1.8 * nW.sigma, `correlated MF sigma ${nC.sigma} vs white ${nW.sigma}`);
assert.ok(nW.thr > 1.0, "best-of-25 null threshold is above zero mean");
ok("matched-filter noise measured empirically (correlated noise inflates sigma)");

// 8) Follow-up: KNOWN target without detections is not CONFIRMED_KNOWN.
const flat = new Float32Array(N * N).map(() => gauss() * 0.3);
const epochs = [1, 2, 3].map((i) => ({ valid: true, snr: 0.4, nullThr: 3.1, mjd: 60000 + i }));
const v = evaluateVerdict({ skybot: { status: "KNOWN_MPC", match: { name: "2015 TQ454" } }, siteLonDeg: SITE_LON.decam }, epochs, flat, null, N, N);
assert.ok(!v.verdict.startsWith("CONFIRMED_KNOWN"), v.verdict);
ok("KNOWN target needs actual detections for CONFIRMED_KNOWN");

// 9) Ledger counts from statuses; synthetic skipped; unverified separate; FAR not invented.
const sc = countStatuses([
  { skybot: { status: "TRUE_UNKNOWN_CANDIDATE" } }, { skybot: { status: "UNKNOWN_CANDIDATE" } },
  { skybot: { status: "UNVERIFIED_QUERY_FAILED" } }, { skybot: { status: "KNOWN_MPC" } },
  { skybot: { status: "TRUE_UNKNOWN_CANDIDATE" }, synthetic: true },
]);
assert.deepEqual([sc.total, sc.unknown, sc.unverified, sc.known], [4, 2, 1, 1]);
assert.match(summarizeCounts(sc, undefined), /FAR: not measured/);
assert.match(summarizeCounts(sc, { nTracks: 2, seed: 1 }), /FAR: 2 null-test tracks/);
ok("ledger counts computed from catalog statuses");

console.log(`\nAll ${n} checks passed.`);
