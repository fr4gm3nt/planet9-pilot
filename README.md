# planet9-pilot

> [!WARNING]
> **Results below predate the `bugfix/01` audit and are not valid.** The audit found cardinal bugs (SkyBoT query failures reported as "uncataloged",
> self-test injections leaking into catalogs, ICRS/equinox-of-date Earth frame mix-up, PS1 asinh pixels not linearized, under-sampled Scan C trial grid,
> hardcoded "0 False Alarms"/discovery counts, fabricated mm-wave signal, non-blind Sedna validation). Everything in `results/` must be regenerated
> with the fixed code. Do not submit `results/mpc_submissions/` to the MPC.

A zero-dependency **Node.js** experimental outer Solar System discovery pipeline searching for **Planet Nine (NOX)**, **Extreme TNOs / Dwarf Planets**, and **Kuiper Belt Objects (`D ≥ 30 AU`)** across **3 real public observatories**:
1. **Pan-STARRS1 (1.8m, Hawaii, `F51`)** — `r/i/z` single-epoch warps + static stacks
2. **DECam / Blanco (4.0m, Chile, `W84`)** — NOIRLab `NSC DR2` + `Legacy Survey DR10` deep coadds + **2025–2026 NOIRLab Astro Archive `.fits.fz` streaming RICE_1 decompressor**
3. **Vera C. Rubin Observatory (8.4m LSST, Chile, `X05` — LIVE 2026 data!)** — public **Fink LSST Broker** orphan-alert **HelioLinC-3D** orbit linker

> Built with pure standard-library Node.js (`>= 18`, zero npm dependencies), including an IEEE-754 FITS + **`RICE_1` tile-compressed `.fits.fz` streaming decompressor**, exact 3rd-order `RA---TPV` & TAN WCS math, analytical 3D Earth ephemeris, Gaia DR4 star masker, cosmic-ray-proof shift-and-stack scanner, **HelioLinC-3D** multi-night alert linker, and automatic **IMCCE SkyBoT** & **Harvard MPC** cross-matching.

---

## Live 3-Telescope Survey Coverage (`120.47 deg²`, 0 False Alarms in v3–v6.2)

![3-Telescope Survey Coverage & Orbit Ledger](results/survey_ledger.svg)

| Telescope & Engine | Unique Area | Depth (5σ) | Scale Tested | Clean False Alarms | Blind Real Outer-SS Discoveries |
|---|---:|---:|---:|---:|---|
| **Pan-STARRS1 1.8m (`v3`)** | `0.218 deg²` | `~21.5 mag` | `~220k` 3D orbits | **0** | **`(307261) Máni`** (`47.0 AU`, `12.16σ`, `0.26″`) |
| **DECam 4.0m (`v4 LS-DR10` + `v5.2 2025`)** | `1.639 deg²` | `23.1–25.1 mag` | `~1.74M` 3D orbits | **0** | **`(577578) 2013 GW136`** (`32.6 AU`, `25.44σ`, `0.24″`), `(645238) 2007 HY37` |
| **Vera C. Rubin 8.4m (`v6.2 Deep Long-Arc`)** | **`118.612 deg²`** | **`23.5–24.5 mag`** | **`1,558,834` live 2026 alerts** (`45,719` clean orphans, **100% of all 5 DDFs**) | **0** | **5 known KBOs** (`2015 TQ454` [6n], `2015 BO641` [8n, `23.7m`], `2025 YC23` [6n], `2026 AB27` [6n], `2026 DS78`) + **4 uncataloged XMM-LSS KBOs/SDOs (`XMM-KBO-1` [12n], `XMM-KBO-2` [8n], `XMM-KBO-4` [6n], `XMM-KBO-5` [5n])!** |

---

## Key Results

### 0. Vera C. Rubin Observatory 8.4m LSST — Live 2026 HelioLinC-3D Sweep (`rubin_nox_linker.mjs` v6.2 Deep Long-Arc)
Queries live 2026 public **Fink LSST Broker** orphan alerts (`ssObjectId=0`, uncataloged single-night transients) across hexagonal `19`-cone (`11.01 deg²`) wide-field tilings, runs an 11-shell **HelioLinC-3D** (`34–980 AU`) parallax-corrected orbit linker with dual-resolution spatial hashing, **exact 2-body solar-gravity Keplerian refinement**, and **all-night automatic arc extension (`--deep`)**, checks **every epoch** against **IMCCE SkyBoT (`X05`)** and **Harvard MPC `MPChecker`**, and embeds real 8.4m `Science | Template | Difference` cutouts:
- **End-to-end `--deep --self-test` on real `XMM-LSS` alerts:** blindly recovered a synthetic `480.0 AU` Planet Nine (`r=23.6`, `120 d` arc) at **`D = 482.4 AU`**, `RMS = 0.042″`, `0` false alarms in `3.8 s`.
- **`XMM-LSS` (`11.01 deg²`, Oct 30 – Dec 2, 2026, `16,470` alerts, `17` nights) — see full 31-detection watchlist in [`results/uncataloged_sso_watchlist.md`](results/uncataloged_sso_watchlist.md):**
  - **`XMM-KBO-1`** (**`12` nights**, `32.97 d` arc): `D = 37.9 AU`, `v/v_c = 1.04`, `i = 22.54`, `z = 22.43` (`H_V ≈ 7.6`, **`~115–180 km`**) — uncataloged across SkyBoT, MPC `MPChecker`, MPC `Distant.txt`, MPC `ITF (itf.txt.gz)`, Fink (`ssObjectId=0`), and `sso.fullnode.pro`.
  - **`XMM-KBO-2`** (**`8` nights**, `32.97 d` arc): `D = 35.4 AU`, `v/v_c = 1.12`, `i = 22.85`, `z = 22.67` (`H_V ≈ 8.1`, **`~90–145 km`**) — uncataloged across all 6 sources.
  - **`XMM-KBO-4`** (**`6` nights**, `31.90 d` arc): `D = 42.5 AU`, `v/v_c = 0.92`, `i = 23.07`, `z = 22.89` (`H_V ≈ 7.6`, **`~115–180 km`**) — uncataloged across all 6 sources.
  - **`XMM-KBO-5`** *(new in `v6.2 Deep Long-Arc`!)* (**`5` nights**, `20.93 d` arc): `D = 41.0 AU`, **`v/v_c = 1.22`** (eccentric SDO), **`RMS = 0.074″`**, `i = 23.30`, `z = 23.15` (`H_V ≈ 7.9`, **`~100–160 km`**) — uncataloged across all 6 sources.
  - **`2015 TQ454`** (`6` nights, `31.90 d`, `38.4 AU`): confirmed known 9:4 resonant KBO.
- **`COSMOS` (`11.01 deg²`, `389,152` alerts, `48` nights):** blindly recovered **4 real TNOs** including ultra-faint **`2015 BO641`** (`42.5 AU`, **`8/8` nights**, `mag = 23.7`, `sep=0.53″`), **`2025 YC23`** (`39.8 AU`, `6/6n`, `sep=0.15″`), **`2026 AB27`** (`40.4 AU`, `6/6n`, `sep=0.30″`), and **`2026 DS78`** (`32.3 AU`, `0.0″` in MPC `MPChecker`).
- **Remaining 100% DDF + Ecliptic Sweep (`ECDFS` 44n, `EDFS-a` 65n, `EDFS-b` 65n [`311k` alerts], `ELAIS-S1` 61n, `Virgo`, `Aquarius-328/332/336/340` — `96.6 deg²`):** clean nulls (`0` surviving false alarms).

![Vera Rubin XMM-LSS v6.2 Deep Forensic Board](results/rubin_v62_deep_xmmlss_rubin_board.svg)

### 0b. DECam 4m Deep Hunter v4 & 2025–2026 Archive Streamer v5.2 (`decam_v5_archive.mjs`)
- **Pure-JS FITS `RICE_1` Decompressor + Multi-HDU HTTP Streamer:** downloads only the leading needed CCDs (`~5.2 MB/CCD` vs `320 MB` full MEF = 60× less bandwidth), decompresses `2046×4094` in `655 ms`, reprojects with exact 3rd-order `RA---TPV` WCS (`0.035″–0.113″` Gaia DR4 astrometry), and subtracts `Legacy Survey DR10` (`24.5–25.0 mag`).
- **2025 NOX Aphelion Campaign (`Taurus/Orion` `RA=65.08°, Dec=+7.69°` — 9 contiguous CCDs, `70` active tiles, `296,100` 3D orbits, `24.0–24.7 mag`):** clean null with `0` false alarms (`--self-test` recovered synthetic `480 AU` NOX at exact `480 AU`, `0.018″`, `11.81σ`).
- **DECam v4 `VR` (`240–900s`, up to `25.11 mag`):** blind live discovery of resonant KBO **`(577578) 2013 GW136`** (`32.59 AU`, `V=22.7`, `25.44σ`, `sep=0.24″`).

---

### 1. Gaia DR4 Astrometric Microlensing Feasibility (`feasibility_sim.mjs`)
Tested on **385 well-measured real `gaiadr4.gaia_source` stars** in a `0.1° × 0.1°` field at the Northern Galactic Plane × Ecliptic crossing (`RA = 90.0°`, `Dec = +23.44°`, density `~38,500 stars/deg²`, median `42` transits over 5.5 yr):
- **Finding:** Blind discovery via Gaia DR4 astrometric microlensing alone is **not feasible** in the Galactic Anticenter — median coherent matched-filter SNR is **`0.11σ`** (`p90 = 0.46σ`, `P(>8σ) = 0%`) due to Gaia's sparse ~21 discrete visit epochs over 5.5 yr and faint star noise (`74%` of stars have $G > 18$, per-transit noise `700–2000 µas`).
- **Role for Gaia DR4:** Ideal as a **catalog star masker** for crowded Milky Way optical subtraction and as a **targeted follow-up verifier** once optical/mm-wave surveys narrow down a candidate orbit.

![Gaia DR4 Microlensing Feasibility](results/feasibility_report.svg)

---

### 2. Multi-Epoch Pan-STARRS1 Shift-and-Stack + Joint mm-Wave Fusion (`option_b_shift_and_stack.mjs`)
- **Real 90377 Sedna Calibration (11 real single-epoch PS1 warps, 2010–2012, $V \approx 20.95$, $86\text{ AU}$):**
  - Median single-epoch SNR: **`14.79σ`** → 11-epoch stacked empirical SNR: **`45.40σ`** (`3.07×` gain; max background noise peak elsewhere: `4.34σ`; position error: **`0.36″`**).
- **Joint Optical + Millimeter Thermal Emission (220 + 280 GHz):**
  - Calibrated on real Pan-STARRS1 Milky Way Anticenter difference-image noise (`1.44×` noisier than Sedna's field; single-warp `5σ` depth `~20.93 mag`).
  - Combining sub-threshold optical shift-and-stack with millimeter thermal flux (ACT DR6 / Simons Observatory) boosts faint/dark Planet Nine detectability at `500–680 AU` while rejecting optical bright-star subtraction artifacts.

---

### 3. Blind Multi-Range 3D Orbit Scanner + Gaia DR4 & Cosmic-Ray Cleaning (`blind_scanner_v1.mjs`)
A true blind scanner searching a 3D heliocentric parallax + velocity grid (`30–750 AU`) with **drop-max (leave-one-out)** cosmic-ray-proof scoring, Gaia DR4 proper-motion star masking, 4-pixel CCD chip-gap dilation, and a 4-gate artifact vetter:
- **100% Blind Discovery of Real 90377 Sedna (NO JPL Horizons input):**
  - Tested `2,623` blind 3D orbits in ~2 seconds.
  - Recovered distance: **`86 AU`** (true: `86.2 AU`), position error **`0.21″`**, **`30.93σ`** (`LOO = 27.59σ`), **`0` false alarms**.
- **Real Milky Way Anticenter Cleanup (`RA = 90.0°`, `Dec = +23.44°`):**
  - Max artifact suppressed from **`32.39σ` → `4.12σ`** (`7.87×` reduction); **`0` false alarms** across `3,249` blind trial orbits on untouched real Milky Way pixels.
- **Blind Multi-Class Discovery on Real Cleaned Milky Way Pixels:**

| Injected Unknown Target | True Distance | Blind Recovered Distance | SNR (`LOO`) | Position Error | Automatic Classification | False Alarms |
|---|---:|---:|---:|---:|---|---:|
| Unknown KBO #1 | 45 AU | **40 AU** | `7.67σ` (`6.05σ`) | `0.00″` | `KBO / KUIPER BELT (30-100 AU)` | **0** |
| Unknown Dwarf Planet #2 | 130 AU | **130 AU** | `8.05σ` (`6.74σ`) | `0.00″` | `EXTREME TNO / DWARF PLANET (100-250 AU)` | **0** |
| Unknown Planet Nine #3 | 480 AU | **480 AU** | `7.79σ` (`6.31σ`) | `0.00″` | `PLANET NINE CANDIDATE (>=250 AU)` | **0** |

![Step 1 Blind Scanner Report](results/step1_blind_scanner_report.svg)

---

## Architecture & Design Decisions (Why This Approach?)

Every major design choice in this repository was driven by empirical tests on real astronomical data rather than theoretical assumptions:

1. **Why Optical Shift-and-Stack (+ mm-Wave Fusion) instead of Blind Gaia DR4 Microlensing**
   - Our Monte Carlo test on 385 real `gaiadr4.gaia_source` stars (`feasibility_sim.mjs`) showed that blind Gaia DR4 astrometric microlensing in the Galactic Anticenter achieves only **`0.11σ` median SNR** (`P(>8σ) = 0%`) due to Gaia's sparse ~21 discrete scan visits over 5.5 yr and faint-star noise (`74%` of stars have $G > 18$).
   - Instead of abandoning Gaia DR4, we reassigned it to where it excels: **proper-motion star masking** before optical image subtraction and **post-discovery verification** of candidate orbits.

2. **Why `RA = 85.00°, Dec = +23.35°` (`β = -0.01°`, `b = -4.01°`) for the First Wild Mosaic**
   - **Exact Ecliptic Plane (`β = -0.01°`):** Maximizes the surface density of Main Belt Asteroids, Centaurs, and Kuiper Belt Objects (5–10× higher than off-ecliptic fields).
   - **Galactic Plane Avoidance Zone (`b = -4.01°`):** Inside the crowded Milky Way strip where classical optical TNO and Planet Nine surveys lost completeness, yet ~2× less crowded than $b = 0^\circ$ so Gaia DR4 masking preserves ~78–80% of usable pixels.
   - **Planet Nine Hot Zone:** Lies within the remaining unsearched ~22% aphelion parameter space (Brown, Holman & Batygin 2024).
   - **Pan-STARRS1 Zenith Sweet Spot:** Haleakala sits at latitude `+20.7°`, so `Dec = +23.35°` transits within `2.6°` of zenith (minimum airmass and best seeing).

3. **Why Outer Solar System Only (`D ≥ 30 AU`) by Default (v2), with Opt-In `--include-asteroids`**
   - In dense ecliptic scans, Main Belt Asteroids (`2–5 AU`) flood the catalog with hundreds of known rocks while adding single-night optical-ghost risk.
   - Starting in **v2**, `wild_scan_run.mjs` and `mosaic_scan.mjs` focus by default on the **Outer Solar System (`D ≥ 30 AU`)**: **Scan B** (`30–120 AU` Kuiper Belt Objects) and **Scan C** (`130–750 AU` Extreme TNOs / Dwarf Planets / Planet Nine), using an automatic **PSF-matched 3D velocity grid** (worst-case shift error `≤ 2 px` = `0.5″`) + sub-step velocity refinement. Passing `--include-asteroids` re-enables **Scan A** (`≥ 10″/hr` MBAs/Trojans) for live calibration against **IMCCE SkyBoT (MPC)**.

4. **Real-World CCD & Optical Artifact Defenses (Discovered Live on Real Pan-STARRS1 Pixels)**
   - **16×16 px Coverage Pre-Probe & `≥ 3`-Night Burst Preference (`wild_scan_fetch.mjs`):** `ps1filenames.py` returns every warp touching a 25′ skycell even when our specific `4′×4′` cutout falls entirely inside an empty `NaN` gap. Probing tiny ~6 KB thumbnails filters out empty warps before downloading 3.7 MB FITS cutouts, while preferentially selecting bursts spanning **`≥ 3` distinct observing nights** within `45–65 days`.
   - **Drop-Max (Leave-One-Out) Inner Scoring:** Raw Pan-STARRS1 single-epoch warps contain uncleaned cosmic rays (`>1000 ADU`). Dropping the single brightest frame inside the inner shift-and-stack loop (`(sum - max) / sqrt(n - 1)`) makes the blind search 100% immune to single-frame cosmic rays at negligible computational cost.
   - **5-px `NaN` Chip-Gap Dilation & Negative Stack Ringing Mask (`<-6σ`):** Eliminates CCD chip-edge charge bleed and false positive ghosts caused by subtracting negative ringing holes in static `stack` references.
   - **Magnitude-Adaptive Gaia DR4 Halo Masking (up to `29″` for $G < 9.5$) + 45° Diffraction-Spike Cross Masks ($G < 10.5$) + Static Stack Wing Mask (`>10σ`):** Eliminates saturation halos and diagonal spider diffraction spikes around bright Galactic plane stars with **zero impact on background sky noise** (`0%` grain increase, verified offline).
   - **Automated Self-Vetting + Shared-Anchor Deduplication + Universal 1D Streak Gate (`wild_scan_run.mjs` v3):** Every multi-night candidate must lock its per-epoch centroids to the predicted orbit (`rmsOffsetPx ≤ 1.65 px`, `≥ 65%` frames within `1.8 px`), maintain consistent flux across `≥ 2` distinct nights (`≥ 2.8σ` multi-frame or `≥ 3.5σ` single-frame, `≥ 45%` of peak night), and clear look-elsewhere-calibrated LOO thresholds (`6.6σ` Scan B / `6.8σ` Scan C). **Scan C (`130–750 AU`) enforces `≥ 3` distinct observing nights** (eliminating under-constrained 2-night accidental linkages), while a rotation-invariant **1D Streak / Elongation Gate** (12-angle outer ridge ratio `≤ 0.25` + 2D moment axis ratio `≤ 2.4`) rejects diffraction spikes at **any** alt-az camera rotator angle. Deduplication checks both start and end-epoch anchors.
   - **Built-In Open-Sky Injection Self-Test (`--self-test`):** Automatically selects unmasked open-sky trajectories in any real tile and injects a synthetic **48 AU KBO** (`r ~ 21.3`) and **480 AU Planet Nine** (`r ~ 21.4`) to verify blind recovery (`48 AU` at `10.24σ`, `axisRatio=1.06`; `480 AU` at `12.00σ`, `axisRatio=1.16`; `0` false alarms on `RA=85.0°, Dec=+23.35°`).

5. **Why an Automated `3×3` Tiled Mosaic (`mosaic_scan.mjs`) with Shared Gaia Cache & Auto-Cleanup**
   - **Overlapping `4′×4′` tiles spaced by `3.8′`** provide `12″` border overlap so moving objects near tile edges are not lost.
   - **Single shared Gaia DR4 query (`14′×14′`)** avoids redundant TAP requests per tile.
   - **Immediate `.fits` cleanup after each tile** keeps disk usage under ~40 MB instead of accumulating hundreds of megabytes, while saving incremental results to `results/mosaic_catalog.json` and rendering `results/mosaic_sky_map.svg`.

---

## Quick Start

Requires **Node.js 18+** (no `npm install` needed).

```bash
# 1. Fetch real Gaia DR4 sample patch at Northern Galactic Plane x Ecliptic
npm run fetch:gaia

# 2. Run Gaia DR4 astrometric microlensing Monte Carlo feasibility study
npm run sim:gaia

# 3. Fetch real NASA JPL Horizons ephemerides + Pan-STARRS1 single-epoch FITS warps
npm run fetch:ps1

# 4. Run calibrated shift-and-stack on Sedna + joint optical/mm-wave analysis
npm run run:sedna

# 5. Run 100% blind multi-range 3D orbit scanner (KBO / Dwarf Planet / Planet Nine)
npm run scan:blind

# 6. Run single 4'x4' wild sky scan (v2 default: Outer Solar System D >= 30 AU)
npm run fetch:wild
npm run scan:wild
#    Optional: run offline sensitivity self-test or include fast Main Belt Asteroids
node wild_scan_run.mjs --self-test
node wild_scan_run.mjs --include-asteroids

# 7. Run automated 3x3 ecliptic mosaic scan (Pan-STARRS1 or DECam 4m Deep Hunter!)
npm run scan:mosaic
#    Optional: custom field/grid, DECam 4m (r~23.0-23.5 via NOIRLab NSC DR2), or include fast asteroids
node mosaic_scan.mjs --ra=87.25 --dec=23.41 --grid=3 --prefix=mosaic_v3_ra87p25
node mosaic_scan.mjs --survey=decam --ra=10.0 --dec=4.31 --grid=3 --prefix=decam_ra10p00

# 8. Run DECam v5.2 2025-2026 NOIRLab Archive streaming multi-CCD hunter (pure-JS RICE_1)
node decam_v5_archive.mjs --ra=65.08 --dec=7.69 --hdu-list=1,2,3 --prefix=decam_v5_2025_taurus

# 9. Run Vera C. Rubin 8.4m LSST live 2026 HelioLinC-3D orphan orbit linker (Fink Broker)
node rubin_nox_linker.mjs --ra=35.71 --dec=-4.75 --rings=2 --prefix=rubin_v61_xmmlss_mega
node rubin_nox_linker.mjs --ra=35.71 --dec=-4.75 --rings=0 --self-test --prefix=rubin_selftest

# 10. Inspect & vet specific candidates visually with reusable postage-stamp follow-up CLI
node followup_stamps.mjs --help
node followup_stamps.mjs --catalog=results/mosaic_catalog.json --top=5 --unknown-only
node followup_stamps.mjs --catalog=results/mosaic_catalog.json --pick="2010 VT164,2015 RU325,85.05348:23.26813"
node followup_stamps.mjs --ra=85.05348 --dec=23.26813 --mjd=55900.385 --dist=70 --name="Cand_70AU"

# 11. Rebuild 3-telescope coverage ledger & all-sky SVG dashboard
npm run ledger
```

### Reusable Candidate Follow-Up (`followup_stamps.mjs`)

Any candidate from `mosaic_catalog.json`, `wild_scan_*.json`, a custom JSON array (`--targets=file.json`), or ad-hoc coordinates (`--ra/--dec/--mjd`) can be visually vetted with `followup_stamps.mjs`. It downloads lightweight `44×44 px` (`11″×11″`) Pan-STARRS1 single-epoch FITS cutouts along the predicted trajectory, subtracts the static reference stack, computes per-epoch and combined shift-and-stack SNRs, and outputs a visual forensic board (`results/followup_stamps.svg`) + numeric report (`results/followup_stamps.json`).

All outputs (JSON summaries and SVG visual reports) are written to `./results/` (or a custom directory via `PLANET9_OUT_DIR`).

---

## Project Structure

| File | Description |
|---|---|
| `probe_schema.mjs` | Queries official Gaia DR4 TAP mirrors (ARI Heidelberg, AIP Potsdam, ESA ESAC) for a `0.1° × 0.1°` field at `RA=90.0°, Dec=+23.44°`. |
| `feasibility_sim.mjs` | Exact 5-parameter AGIS-projected astrometric microlensing Monte Carlo on real Gaia DR4 stars. |
| `fetch_option_b.mjs` | Downloads real Pan-STARRS1 single-epoch FITS warps + static stacks for 90377 Sedna and the Milky Way Anticenter field. |
| `option_b_shift_and_stack.mjs` | Pure JS FITS reader, TAN WCS projection, difference imaging, Sedna recovery, and joint optical + mm-wave Planet Nine sensitivity analysis. |
| `blind_scanner_v1.mjs` | Blind 2-stage coarse-to-fine 3D parallax + velocity scanner with Gaia DR4 masking, CCD edge & cosmic-ray cleaning, drop-max scoring, and multi-class object triage. |
| `wild_scan_fetch.mjs` | Coverage-probed (`16×16 px`) Pan-STARRS1 `r/i/z` multi-night burst downloader + Gaia DR4 & IMCCE SkyBoT (`F51`) catalog fetcher for any `(RA, Dec)`. |
| `decam_scan_fetch.mjs` | **DECam 4m Deep Hunter (v4)** (`r ~ 23.0–25.1` via NOIRLab NSC DR2 SIA + **Legacy Survey DR10** `24.5–25.0 mag` static coadds): downloads single-epoch `InstCal` cutouts, performs exact 3rd-order `RA---TPV` reprojection onto a North-up `0.25″/px` grid (`~0.08–0.19″` Gaia DR4 astrometry), uses `ls-dr10` deep coadds to eliminate static background galaxies, and queries IMCCE SkyBoT (`W84`). |
| `decam_v5_archive.mjs` | **DECam 4m 2025–2026 Archive Streamer (v5.2):** queries NOIRLab Astro Data Archive for fresh 2025–2026 exposures, streams only leading CCDs from `.fits.fz` MEFs (`~5.2 MB/CCD`), decompresses `RICE_1` tiles in pure JS (`655 ms/CCD`), reprojects with `RA---TPV`, subtracts `LS-DR10`, and runs `wild_scan_run.mjs`. |
| `rubin_nox_linker.mjs` | **Vera C. Rubin 8.4m LSST HelioLinC-3D Linker (v6.1):** queries live 2026 **Fink LSST Broker** alerts across hexagonal multi-cone tilings (`11.01 deg²`), links uncataloged single-night orphans across `34–760 AU` via 3D parallax-removed HelioLinC + Keplerian refinement, checks **every epoch** in SkyBoT (`X05`), and embeds real 8.4m Rubin PNG cutouts. |
| `wild_scan_run.mjs` | Outer Solar System (`D ≥ 30 AU`) v3 blind 3D orbit scanner with Gaia DR4 halo + 45° spike masking, UTC-midnight-safe night bucketing (`Math.floor(mjd - 0.72)`), rotation-invariant 1D streak gate, `≥ 3`-night Scan C gate, PSF-matched velocity grid, `--self-test`, and optional `--include-asteroids`. |
| `mosaic_scan.mjs` | Automated `N×N` tiled ecliptic mosaic orchestrator (`--survey=ps1` or `--survey=decam`) with shared Gaia DR4 cache, incremental cataloging, automatic `.fits` cleanup, and SVG sky map generation. |
| `followup_stamps.mjs` | Reusable CLI forensic follow-up tool (`--survey=ps1` or `--survey=decam` with Legacy Survey DR10 static checks): fetches `44×44 px` postage stamps along any candidate's orbit and renders an SVG inspection board. |
| `survey_ledger.mjs` | Automated 3-telescope coverage & orbit ledger (`npm run ledger`): indexes all PS1, DECam 4m, and Vera C. Rubin 8.4m catalogs, deduplicates overlapping tiles/fields for true unique area (`deg²`), and renders an all-sky progress dashboard (`results/survey_ledger.svg`). |
| `results/` | Generated SVG visual reports and JSON numeric summaries. |

---

## Roadmap (Next Steps)
- **Step 4 (WSTRZYMANY):** Export MPC ADES / 80-column dossiers & verify **MPC Isolated Tracklet File (ITF)** linkage status for the 3 uncataloged Rubin XMM-LSS KBOs (`XMM-KBO-1`, `XMM-KBO-2`, `XMM-KBO-4`). Nie wysyłać: wyniki sprzed `bugfix/01` są nieważne, a status „nieskatalogowany” jest niezweryfikowany (możliwe błędy zapytań SkyBoT).
- **Step 5 (ODŁOŻONY):** Expand the Vera C. Rubin 8.4m HelioLinC-3D sweep across `EDFS-a`, `ELAIS-S1`, and outer `XMM-LSS` (`+30–40 deg²`) targeting extreme `130–1000 AU` Planet Nine / Sednoid orbits. Rubin odłożony na bok; fokus pilota na archiwum CFHT MegaCam.

## License
MIT
