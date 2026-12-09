// Self-check for cfht_inventory.mjs footprint/coverage maths. Run: node test_cfht_inventory.mjs
import assert from "node:assert/strict";
import { parseRegion, inPoly, nightGrid, coverage } from "./cfht_inventory.mjs";
const sq = (ra, dec, h) => `Polygon ICRS ${ra - h} ${dec - h} ${ra + h} ${dec - h} ${ra + h} ${dec + h} ${ra - h} ${dec + h}`;
const p = parseRegion(sq(10, 10, 0.5));
assert.equal(p.length, 1); assert.equal(p[0].length, 4);
assert.ok(inPoly(10, 10, p[0])); assert.ok(!inPoly(10.6, 10, p[0])); assert.ok(!inPoly(10, 9.4, p[0]));
assert.ok(inPoly(359.9, 0, parseRegion(sq(0, 0, 0.5))[0]), "RA wrap");
// 3 exposures on 3 nights, offset by half a field in RA: overlap is 0.5 x 1 deg for nights 1&2, 0.5 x 1 for 2&3, nothing common to all three
const box = { raMin: 9, raMax: 12, decMin: 9, decMax: 11 };
const mk = (ra, d) => ({ sreg: sq(ra, 10, 0.5), mjd: 57000 + d + 0.7, exp: 300 });
const c = coverage(nightGrid([mk(10, 0), mk(10.5, 1), mk(11, 2), { ...mk(10, 0), mjd: 57000.8 }], box));
// two 0.5 deg(RA) x 1 deg(Dec) strips, sky area scaled by cos(dec)
assert.ok(Math.abs(c.deg2ge2 - 2 * 0.5 * Math.cos(10 * Math.PI / 180)) < 0.03, `ge2=${c.deg2ge2}`);
assert.equal(c.deg2ge3, 0); assert.equal(c.regions[0].maxNights, 2);
console.log("test_cfht_inventory: OK", JSON.stringify({ ge2: c.deg2ge2, ge3: c.deg2ge3 }));
