// Fetch a real small patch of Gaia data (DR4 if available; falls back to DR3 with a warning and records `tableUsed`) at the Northern Galactic Plane / Ecliptic crossing
// Center: RA = 90.0 deg, Dec = +23.44 deg (ecliptic beta = 0, Galactic l ~ 187 deg, b ~ +0.4 deg)
// Tries official Gaia DR4 TAP mirrors automatically (ARI Heidelberg, AIP Potsdam, ESA ESAC).

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const OUT_DIR = path.join(__dirname, "data");
fs.mkdirSync(OUT_DIR, { recursive: true });

const MIRRORS = [
  { name: "ARI Heidelberg", tap: "https://gaia.ari.uni-heidelberg.de/tap/sync", datalink: "https://gaia.ari.uni-heidelberg.de/datalink/links" },
  { name: "Gaia@AIP Potsdam", tap: "https://gaia.aip.de/tap/sync", datalink: "https://gaia.aip.de/datalink/links" },
  { name: "ESA ESAC", tap: "https://gea.esac.esa.int/tap-server/tap/sync", datalink: "https://gea.esac.esa.int/data-server/datalink/links" },
];

function parseCSV(text) {
  const lines = text.trim().split(/\r?\n/).filter((l) => l.length > 0);
  if (lines.length === 0) return { headers: [], rows: [] };
  const splitLine = (line) => {
    const out = [];
    let cur = "";
    let inQ = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (ch === '"') {
        if (inQ && line[i + 1] === '"') { cur += '"'; i++; }
        else inQ = !inQ;
      } else if (ch === "," && !inQ) {
        out.push(cur); cur = "";
      } else {
        cur += ch;
      }
    }
    out.push(cur);
    return out;
  };
  const headers = splitLine(lines[0]);
  const rows = lines.slice(1).map((line) => splitLine(line));
  return { headers, rows };
}

async function tapCSV(tapUrl, adql, timeoutMs = 25000) {
  const params = new URLSearchParams({
    REQUEST: "doQuery",
    LANG: "ADQL",
    FORMAT: "csv",
    QUERY: adql,
  });
  const ctrl = new AbortController();
  const timer = setTimeout(() => ctrl.abort(), timeoutMs);
  try {
    const res = await fetch(tapUrl, {
      method: "POST",
      headers: { "Content-Type": "application/x-www-form-urlencoded" },
      body: params.toString(),
      signal: ctrl.signal,
    });
    const text = await res.text();
    if (!res.ok) {
      throw new Error(`HTTP ${res.status}: ${text.slice(0, 300)}`);
    }
    return parseCSV(text);
  } finally {
    clearTimeout(timer);
  }
}

async function main() {
  let active = null;
  let dr4Tables = [];

  for (const m of MIRRORS) {
    console.log(`Probing mirror: ${m.name} (${m.tap})...`);
    try {
      const res = await tapCSV(m.tap, `
        SELECT table_name
        FROM tap_schema.tables
        WHERE table_name LIKE '%gaiadr4%' OR schema_name = 'gaiadr4'
        ORDER BY table_name
      `);
      const names = res.rows.map((r) => r[0]);
      console.log(`  -> OK! Found ${names.length} gaiadr4 tables.`);
      if (names.length > 0) {
        active = m;
        dr4Tables = names;
        break;
      }
      // If no gaiadr4 yet, check what schemas exist
      const sch = await tapCSV(m.tap, `SELECT schema_name FROM tap_schema.schemas`);
      console.log(`  -> Schemas on ${m.name}:`, sch.rows.map((r) => r[0]).join(", "));
    } catch (e) {
      console.log(`  -> Failed: ${e.message.slice(0, 150)}`);
    }
  }

  if (!active) {
    // Fallback to checking gaiadr3 on ARI/AIP if DR4 mirror is still syncing
    for (const m of MIRRORS) {
      try {
        const res = await tapCSV(m.tap, `SELECT table_name FROM tap_schema.tables WHERE table_name LIKE '%gaia_source%'`);
        if (res.rows.length > 0) {
          active = m;
          dr4Tables = res.rows.map((r) => r[0]);
          console.log(`Fallback active mirror ${m.name}, tables:`, dr4Tables.slice(0, 10));
          break;
        }
      } catch {}
    }
  }

  if (!active) throw new Error("All Gaia TAP mirrors unavailable.");

  fs.writeFileSync(path.join(OUT_DIR, "gaiadr4_tables.json"), JSON.stringify({ mirror: active, tables: dr4Tables, dr4Found: dr4Tables.some((t) => /gaiadr4/i.test(t)) }, null, 2));
  console.log("Using mirror:", active.name);
  console.log("Sample tables:", dr4Tables.filter((t) => /source|epoch|astrom/i.test(t)).slice(0, 20));

  const sourceTable =
    dr4Tables.find((t) => t === "gaiadr4.gaia_source") ||
    dr4Tables.find((t) => /gaiadr4.*gaia_source$/i.test(t)) ||
    dr4Tables.find((t) => /gaiadr3.*gaia_source$/i.test(t)) ||
    dr4Tables[0];
  // Record what was ACTUALLY used; downstream scripts must not assume DR4.
  const release = /gaiadr4/i.test(sourceTable) ? "Gaia DR4" : /gaiadr3/i.test(sourceTable) ? "Gaia DR3" : `unknown (${sourceTable})`;
  const isFallback = release !== "Gaia DR4";
  console.log("Selected source table:", sourceTable, `(${release})`);
  if (isFallback) console.warn(`WARNING: Gaia DR4 gaia_source not available — FALLING BACK to ${sourceTable} (${release}). Outputs are labelled accordingly.`);

  // Check available columns
  const colRes = await tapCSV(active.tap, `
    SELECT column_name
    FROM tap_schema.columns
    WHERE table_name = '${sourceTable}'
  `);
  const cols = new Set(colRes.rows.map((r) => r[0]));
  const wanted = [
    "source_id",
    "ra",
    "dec",
    "ra_error",
    "dec_error",
    "parallax",
    "parallax_error",
    "pmra",
    "pmdec",
    "phot_g_mean_mag",
    "ruwe",
    "astrometric_excess_noise",
    "astrometric_n_good_obs_al",
    "astrometric_matched_transits",
    "astrometric_sigma5d_max",
    "has_epoch_astrometry",
  ].filter((c) => cols.has(c));
  console.log("Selected columns:", wanted.join(", "));

  // Fetch real stars in a 0.1 x 0.1 deg box at RA = 90.0, Dec = +23.44 (Northern Galactic Plane x Ecliptic)
  const ra0 = 90.0;
  const dec0 = 23.44;
  const halfDec = 0.05;
  const halfRa = halfDec / Math.cos((dec0 * Math.PI) / 180);

  console.log(`Fetching 0.1 x 0.1 deg real star field at RA=${ra0}, Dec=${dec0}...`);
  const patchRes = await tapCSV(active.tap, `
    SELECT ${wanted.join(", ")}
    FROM ${sourceTable}
    WHERE ra BETWEEN ${ra0 - halfRa} AND ${ra0 + halfRa}
      AND dec BETWEEN ${dec0 - halfDec} AND ${dec0 + halfDec}
  `, 60000);

  const starCount = patchRes.rows.length;
  console.log(`Retrieved ${starCount} stars in 0.01 deg^2 (density = ${(starCount / 0.01).toFixed(0)} stars/deg^2)!`);

  const numericRows = patchRes.rows.map((r) => {
    const obj = {};
    patchRes.headers.forEach((h, i) => {
      if (h === "source_id") obj[h] = r[i];
      else obj[h] = r[i] === "" || r[i] == null ? null : Number(r[i]);
    });
    return obj;
  });

  fs.writeFileSync(
    path.join(OUT_DIR, "gaia_patch_0p1deg.json"),
    JSON.stringify({ mirror: active.name, table: sourceTable, tableUsed: sourceTable, release, isFallback, center: { ra: ra0, dec: dec0 }, area_deg2: 0.01, count: starCount, stars: numericRows }, null, 2)
  );

  // Also check if epoch astrometry table exists directly in TAP
  const epochTable = dr4Tables.find((t) => /gaiadr4.*epoch_astrometry$/i.test(t));
  if (epochTable) {
    console.log(`Found direct TAP epoch astrometry table: ${epochTable}! Checking columns...`);
    const eCols = await tapCSV(active.tap, `SELECT column_name, datatype FROM tap_schema.columns WHERE table_name = '${epochTable}'`);
    console.log("Epoch table columns:", eCols.rows.map((r) => r[0]).join(", "));
    fs.writeFileSync(path.join(OUT_DIR, "epoch_table_columns.json"), JSON.stringify(eCols.rows, null, 2));

    // Fetch real epoch astrometry for 6 representative stars across G=12..20
    const bins = [12, 14, 16, 18, 19.5, 20.5];
    const picked = [];
    for (const targetG of bins) {
      let best = null, bestD = Infinity;
      for (const s of numericRows) {
        if (s.phot_g_mean_mag == null) continue;
        const d = Math.abs(s.phot_g_mean_mag - targetG);
        if (d < bestD) { bestD = d; best = s; }
      }
      if (best) picked.push(best);
    }
    const idList = picked.map((s) => s.source_id).join(",");
    console.log(`Fetching real epoch astrometry for ${picked.length} representative stars...`);
    try {
      const epRes = await tapCSV(active.tap, `SELECT * FROM ${epochTable} WHERE source_id IN (${idList})`, 60000);
      console.log(`Retrieved ${epRes.rows.length} real epoch measurements!`);
      fs.writeFileSync(path.join(OUT_DIR, "epoch_samples.json"), JSON.stringify({ headers: epRes.headers, rows: epRes.rows }, null, 2));
    } catch (e) {
      console.log("Direct epoch query failed:", e.message.slice(0, 200));
    }
  } else {
    console.log("No direct TAP epoch_astrometry table on this mirror; checking DataLink for 1 sample star...");
    const sample = numericRows.find((s) => s.phot_g_mean_mag && s.phot_g_mean_mag < 16);
    if (sample) {
      try {
        const dlRes = await fetch(`${active.datalink}?ID=${encodeURIComponent(`${release} ${sample.source_id}`)}`);
        const dlTxt = await dlRes.text();
        fs.writeFileSync(path.join(OUT_DIR, "sample_datalink.xml"), dlTxt.slice(0, 8000));
        console.log("DataLink preview length:", dlTxt.length);
      } catch (e) {
        console.log("DataLink check skipped:", e.message);
      }
    }
  }

  console.log("SUCCESS! Data saved to", OUT_DIR);
}

main().catch((err) => {
  console.error("FATAL:", err);
  process.exit(1);
});
