// Offline check of the static-source veto (no network): node test_static_veto.mjs
import assert from "node:assert/strict";
import { predictSkyPosition, staticVetoRadius, staticVetoCheck, applyStaticVeto, trackSnr } from "./wild_scan_run.mjs";

// Real false candidate C-1 (results/cfht_p9s1_B_s1_catalog.json, tile CFHT_T2_2, loose-gate variant B).
const C1 = { scan: "SCAN_C_EXTREME_TNO_P9", distAU: 516.1, vEastAuYr: -0.068, vNorthAuYr: 0.211, ra: 81.320907, dec: 11.370503, mjdRef: 57310.44671, x: 657, y: 788, endX: 719.9, endY: 768.3, snr: 7.69, looSnr: 6.53, perFrame: [2.5, 1.35, -0.35, 1.54, 4.73, 2.97, 2.22, 2.37, null, null, 3.42, 3.58], tileId: "CFHT_T2_2" };
const MJDS = [57310.44671, 57310.56445, 57310.61264, 57310.65028, 57313.41967, 57313.48235, 57313.54269, 57313.60586, 57314.41993, 57314.49348, 57314.54856, 57314.61467];
const trackOf = (c) => MJDS.map((mjd) => ({ mjd, ...predictSkyPosition(c.ra, c.dec, c.mjdRef, c.distAU, c.vEastAuYr, c.vNorthAuYr, mjd) }));
const sep = (a, b) => Math.hypot((a.ra - b.ra) * Math.cos(a.dec * Math.PI / 180), a.dec - b.dec) * 3600;
// The two PS1 DR2 stack sources found near the track.
const PS1 = [
  { ra: 81.31774, dec: 11.36984, mag: 19.79, src: "ps1" }, // star, 1.0" from track during night 2
  { ra: 81.31639, dec: 11.36895, mag: 23.58, src: "ps1" }, // faint source, 0.7" from the track end (night 3)
];
let n = 0; const ok = (m) => console.log(`ok ${++n} - ${m}`);

// radius law
assert.equal(staticVetoRadius(23.6), 1.5); assert.equal(staticVetoRadius(17), 3.0); assert.equal(staticVetoRadius(null), 1.5);
assert.ok(Math.abs(staticVetoRadius(20) - 2.25) < 1e-9); ok("radius law: 1.5\" (r>=22) .. 3\" (r<=18), linear");

// reconstructed track matches the catalogue entry (16.5" long, ends where PS1 source 2 is)
const tr = trackOf(C1);
assert.ok(Math.abs(sep(tr[0], tr[11]) - 16.5) < 0.6, `arc ${sep(tr[0], tr[11])}`);
ok(`C-1 track reconstructed (arc ${sep(tr[0], tr[11]).toFixed(1)}")`);

const withTrack = (c) => ({ ...c, trackSky: tr.map((p) => [p.ra, p.dec, p.mjd]) });
const MINLOO = 6.8; // --min-loo-c default
// C-1: nights 2 and 3 contaminated (both sources), only night 1 clean -> rejected, reason recorded
{
  const r = applyStaticVeto([withTrack(C1)], PS1, true, MINLOO);
  assert.equal(r.kept.length, 0); assert.equal(r.vetoed.length, 1);
  const v = r.vetoed[0].staticVeto;
  assert.equal(v.reason, "static_source_on_track"); assert.equal(v.vetoReason, "fewer_than_2_clean_nights");
  assert.deepEqual(v.contaminatedNights.sort(), [Math.floor(57313.5 - 0.72), Math.floor(57314.5 - 0.72)]);
  assert.equal(v.cleanNights.length, 1); assert.ok(v.sepArcsec < v.radiusArcsec); assert.ok(v.cleanSnr != null);
  ok(`C-1 rejected: contaminated nights ${v.contaminatedNights}, clean nights ${v.cleanNights.length}, cleanSnr=${v.cleanSnr}`);
}
// Only the star (night 2) contaminated, but the remaining nights of C-1 are weak -> rejected on clean SNR
{
  const r = applyStaticVeto([withTrack(C1)], [PS1[0]], true, MINLOO);
  assert.equal(r.vetoed.length, 1); assert.equal(r.vetoed[0].staticVeto.vetoReason, "clean_snr_below_threshold");
  assert.equal(r.vetoed[0].staticVeto.cleanNights.length, 2); ok("C-1 with only night 2 contaminated: clean SNR too low -> rejected");
}
// Contaminated in 1 night, strong signal in the other 2 nights -> kept (with diagnostics)
{
  const strong = { ...C1, perFrame: [5, 5, 5, 5, 1, 1, 1, 1, 5, 5, 5, 5] };
  const { looSnr } = trackSnr([5, 5, 5, 5, 5, 5, 5, 5]); assert.ok(looSnr > MINLOO);
  const r = applyStaticVeto([withTrack(strong)], [PS1[0]], true, MINLOO);
  assert.equal(r.vetoed.length, 0); assert.equal(r.kept.length, 1);
  assert.equal(r.kept[0].staticContaminated.contaminatedNights.length, 1); assert.equal(r.kept[0].staticVetoUnchecked, undefined);
  ok(`1 contaminated night + strong clean nights kept (cleanLoo=${r.kept[0].staticContaminated.cleanLooSnr})`);
}
const hit = staticVetoCheck(withTrack(C1), [PS1[0]], MINLOO); assert.equal(hit.night, Math.floor(57313.5 - 0.72)); assert.ok(hit.sepArcsec < 1.3);
const hit2 = staticVetoCheck(withTrack(C1), [PS1[1]], MINLOO); assert.equal(hit2.night, Math.floor(57314.5 - 0.72)); assert.ok(hit2.sepArcsec < 1.0);
ok(`distances: star r=19.8 night 2 (${hit.sepArcsec}" < ${hit.radiusArcsec}"), faint r=23.6 night 3 (${hit2.sepArcsec}" < ${hit2.radiusArcsec}")`);

// same track in an empty field (sources only far away / on a different track) passes
const far = PS1.map((s) => ({ ...s, ra: s.ra + 0.01, dec: s.dec + 0.01 }));
const pass = applyStaticVeto([withTrack(C1)], far, true, MINLOO);
assert.equal(pass.kept.length, 1); assert.equal(pass.vetoed.length, 0); assert.equal(pass.kept[0].staticVetoUnchecked, undefined);
const empty = applyStaticVeto([withTrack(C1)], [], true, MINLOO);
assert.equal(empty.kept.length, 1); ok("track in an empty field is kept (no flag)");

// PS1 unavailable (Gaia only, no hit): kept but flagged; no sources at all / no track: flagged, never silently vetoed
const gaiaOnly = applyStaticVeto([withTrack(C1)], far, false, MINLOO);
assert.equal(gaiaOnly.kept[0].staticVetoUnchecked, true);
assert.equal(applyStaticVeto([C1], null, false, MINLOO).kept[0].staticVetoUnchecked, true);
assert.equal(applyStaticVeto([C1], PS1, true, MINLOO).kept[0].staticVetoUnchecked, true);
ok("PS1 missing / no track -> staticVetoUnchecked flag");
console.log(`all ${n} static-veto checks passed`);
