// Offline regression checks for the DECam / CFHT review fixes. Run: node test_decam_cfht_fixes.mjs
import assert from "node:assert/strict";
import { dequantizeTile, nightKey, querySkyBoT, markSkybotUnverified, applyLSCoverage } from "./decam_v5_archive.mjs";
import { blinkVerdict, archivalStatus, searchRadiusPx, nearestExposure, parseAllImageHDUs } from "./cfht_epoch_blink.mjs";

const test = async (name, fn) => { await fn(); console.log(`ok - ${name}`); };

// Independent implementation of the FITS-standard dither sequence for the forward (quantize) direction.
const rand = (() => {
  const r = new Float32Array(10000);
  let seed = 1;
  for (let i = 0; i < 10000; i++) { const t = 16807 * seed; seed = t - 2147483647 * Math.floor(t / 2147483647); r[i] = seed / 2147483647; }
  assert.equal(seed, 1043618065, "FITS std: 10000th seed must be 1043618065");
  return r;
})();

await test("SUBTRACTIVE_DITHER_1 quantize -> dequantize round-trip within zscale/2", () => {
  const n = 12000, zscale = 0.37, zzero = 100.5, zdither0 = 4242;
  for (const tileIdx of [0, 5, 9999]) {
    const vals = Float64Array.from({ length: n }, (_, i) => zzero + 50 * Math.sin(i * 0.013) + (i % 7) * 0.11);
    const ints = new Int32Array(n);
    let iseed = (tileIdx + zdither0 - 1) % 10000, next = Math.floor(rand[iseed] * 500);
    for (let i = 0; i < n; i++) {
      ints[i] = Math.round((vals[i] - zzero) / zscale + rand[next] - 0.5);
      if (++next === 10000) { if (++iseed === 10000) iseed = 0; next = Math.floor(rand[iseed] * 500); }
    }
    const out = dequantizeTile(ints, zscale, zzero, tileIdx, zdither0, "SUBTRACTIVE_DITHER_1");
    let maxErr = 0;
    for (let i = 0; i < n; i++) maxErr = Math.max(maxErr, Math.abs(out[i] - vals[i]));
    assert.ok(maxErr <= zscale / 2 + 1e-4, `tile ${tileIdx}: max err ${maxErr} > zscale/2`);
    // Wrong tile seed must NOT round-trip (proves the dither is actually being removed per tile)
    const wrong = dequantizeTile(ints, zscale, zzero, tileIdx + 1, zdither0, "SUBTRACTIVE_DITHER_1");
    let bad = 0;
    for (let i = 0; i < n; i++) if (Math.abs(wrong[i] - vals[i]) > zscale / 2 + 1e-4) bad++;
    assert.ok(bad > n / 10, "wrong seed should break the round-trip");
  }
  const sp = dequantizeTile(Int32Array.from([-2147483647, -2147483646, 3]), 2, 1, 0, 1, "SUBTRACTIVE_DITHER_2");
  assert.ok(Number.isNaN(sp[0]));
  assert.equal(sp[1], 0);
  assert.deepEqual([...dequantizeTile(Int32Array.from([3]), 2, 1, 0, 1, "NO_DITHER")], [7]);
});

await test("CTIO night key is stable across UTC midnight", () => {
  const mjd = (iso) => Date.parse(iso) / 86400000 + 40587;
  const eve = mjd("2024-03-01T23:30:00Z"); // 20:30 local (CLT-3) Mar 1
  const morn = mjd("2024-03-02T08:30:00Z"); // 05:30 local Mar 2, same night
  const nextEve = mjd("2024-03-02T23:30:00Z");
  assert.notEqual(Math.floor(eve), Math.floor(morn), "sanity: UTC floor splits the night");
  assert.equal(nightKey(eve), nightKey(morn));
  assert.equal(nightKey(nextEve), nightKey(eve) + 1);
});

await test("LS-DR10 out-of-footprint zeros -> NaN and < 75% coverage rejected", () => {
  const d = new Float32Array(100).fill(1.5);
  for (let i = 0; i < 30; i++) d[i] = 0;
  const r = applyLSCoverage({ header: {}, nx: 10, ny: 10, data: d });
  assert.match(r.error, /coverage 70\.0%/);
  const ok = applyLSCoverage({ header: {}, nx: 10, ny: 10, data: new Float32Array(100).fill(2).fill(0, 0, 10) });
  assert.equal(ok.validFrac, 0.9);
  assert.ok(Number.isNaN(ok.data[0]));
});

await test("epoch-blink: non-detection in a shallower survey is INCONCLUSIVE, not absent", () => {
  const shallowOld = { valid: true, peakSnr: 1.2, nSearchPx: 1800, depth5Sigma: 22.0 };
  const noPs1 = { valid: false };
  const disc = { valid: true, peakSnr: 9.0, nSearchPx: 1800 };
  assert.equal(archivalStatus(shallowOld, 23.5), "TOO_SHALLOW");
  assert.equal(blinkVerdict(noPs1, shallowOld, disc, 23.5), "INCONCLUSIVE (too shallow)");
  assert.equal(blinkVerdict(noPs1, { ...shallowOld, depth5Sigma: null }, disc, 21.0), "INCONCLUSIVE (too shallow)");
  assert.equal(blinkVerdict(noPs1, shallowOld, disc, 21.0), "PASS_GENUINE_MOVING_OR_TRANSIENT");
  assert.equal(blinkVerdict(noPs1, shallowOld, disc, null), "INCONCLUSIVE (too shallow)");
  // 3.5 sigma in a ~1800-px search circle is consistent with noise (look-elsewhere), not a faint static source
  assert.notEqual(archivalStatus({ ...shallowOld, peakSnr: 3.5 }, 21), "FAINT");
  assert.equal(archivalStatus({ ...shallowOld, peakSnr: 6 }, 21), "DETECTED");
});

await test("epoch-blink: search radius >= 3x WCS jitter, nearest discovery exposure, BITPIX 32/-64", () => {
  assert.ok(searchRadiusPx(0.187) * 0.187 >= 3 * 1.48);
  assert.ok(searchRadiusPx(0.25) * 0.25 >= 3 * 1.48);
  const exps = [{ obsId: "a", mjd: 60200.3 }, { obsId: "b", mjd: 60205.4 }, { obsId: "c", mjd: 60210.5 }];
  assert.equal(nearestExposure(exps, 60205.38).obsId, "b");

  const fits = (bitpix, cards, write) => {
    const hdr = [`SIMPLE  =                    T`, `BITPIX  = ${String(bitpix).padStart(20)}`, `NAXIS   =                    2`,
      `NAXIS1  =                    2`, `NAXIS2  =                    2`, ...cards, "END"].map((c) => c.padEnd(80)).join("").padEnd(2880);
    const data = Buffer.alloc(2880);
    write(data);
    return Buffer.concat([Buffer.from(hdr, "ascii"), data]);
  };
  const i32 = parseAllImageHDUs(fits(32, ["BZERO   =                   10", "BSCALE  =                    2", "BLANK   =                   -1"],
    (b) => [1, -1, 3, 4].forEach((v, k) => b.writeInt32BE(v, k * 4))))[0].data;
  assert.deepEqual([i32[0], i32[2], i32[3]], [12, 16, 18]);
  assert.ok(Number.isNaN(i32[1]));
  const f64 = parseAllImageHDUs(fits(-64, [], (b) => [1.5, -2.25, 3, 1e-3].forEach((v, k) => b.writeDoubleBE(v, k * 8))))[0].data;
  assert.deepEqual([...f64], [1.5, -2.25, 3, Math.fround(1e-3)]);
  assert.throws(() => parseAllImageHDUs(fits(8, [], () => {})), /Unsupported FITS BITPIX=8/);
});

await test("SkyBoT failure -> null (one retry) -> UNVERIFIED_QUERY_FAILED", async () => {
  const realFetch = globalThis.fetch;
  let calls = 0;
  try {
    globalThis.fetch = async () => { calls++; throw new Error("offline"); };
    assert.equal(await querySkyBoT(65.08, 7.69, 60400.2, 0.25, 5), null);
    assert.equal(calls, 2, "must retry exactly once");
    globalThis.fetch = async () => new Response("err", { status: 503 });
    assert.equal(await querySkyBoT(65.08, 7.69, 60400.2, 0.25, 5), null);
  } finally {
    globalThis.fetch = realFetch;
  }
  const nights = [{ mjd: 60400.2, objects: [], skybotFailed: true }, { mjd: 60401.2, objects: [] }];
  const dets = markSkybotUnverified([
    { id: 1, skybot: { status: "UNKNOWN_CANDIDATE", match: null } },
    { id: 2, skybot: { status: "KNOWN_MPC", match: { name: "X" } } },
  ], nights);
  assert.equal(dets[0].skybot.status, "UNVERIFIED_QUERY_FAILED");
  assert.equal(dets[1].skybot.status, "KNOWN_MPC");
  assert.equal(markSkybotUnverified([{ skybot: { status: "UNKNOWN_CANDIDATE" } }], [nights[1]])[0].skybot.status, "UNKNOWN_CANDIDATE");
});

console.log("all checks passed");
