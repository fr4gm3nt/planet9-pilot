# planet9-pilot

**A shift-and-stack search for Planet Nine in the CFHT MegaCam archive at CADC.**

Pure Node.js (≥ 18), zero npm dependencies. The pipeline finds multi-night MegaPrime sequences in
the CADC archive, ranks them by how much of the still-allowed Planet Nine parameter space they cover,
downloads only the cutouts it needs through CADC SODA, and runs a blind 3D orbit search for slow movers
(30–900 AU) with a built-in sensitivity self-test and null test.

> [!NOTE]
> **Status (December 2026):** method validated, production scans queued. No detection is claimed.
> Everything in [`results/`](results/) was produced by the audited code on this branch.

---

## Why CFHT?

- **Depth.** A typical 3-night MegaCam r-band sequence (12 × 60 s) reaches **r ≈ 24.0–24.4**. That is
  fainter than ZTF, PS1 and most of DES, the surveys that already excluded ~78% of the
  Planet Nine reference population (Brown & Batygin 2021, 2022).
- **Coverage.** Twenty years of MegaPrime exposures, many taken in ecliptic and Galactic-plane fields
  where wide surveys are incomplete.
- **Under-mined.** Most of these data were taken for other science and have never been searched for
  objects moving 0.1–0.4″/h.

## Pipeline

```
CADC ObsCore TAP ──► cfht_inventory.mjs      all calibrated MegaPrime exposures in |β| ≤ 20°, s_region coverage
                         │
Brown & Batygin P9 ─► p9_cfht_ranking.mjs     which ≥3-night areas could hold P9, given ZTF/DES/PS1 exclusions
reference population     │
                         ▼
                     stage2_run.mjs          tiles a ranked area into 4′×4′ tiles, runs chunks in parallel, resumable
                         │
CADC SODA cutouts ─► cfht_area_a_hunter.mjs  cutout → TPV/TAN reprojection → Gaia astrometry & ZP → per-night templates
                         │
                         ▼
                     wild_scan_run.mjs       blind 3D shift-and-stack: Scan B 30–120 AU, Scan C 130–900 AU
                         │                   + PS1/Gaia static-source veto + SkyBoT (MPC 568) cross-match
                         ▼
                     cfht_epoch_blink.mjs    follow-up: old CFHT epochs + PS1 stack, so static sources show up
```

### Key design decisions

| Problem | Solution |
|---|---|
| A slow mover (P9 at 850 AU moves ~10″ in 4 days) is partly removed by a template built from the same nights | **Leave-own-night-out templates:** each night is differenced against a median of the *other* nights. Gains ~20% SNR over a shared template; ~7% below an ideal template (`test_slow_mover.mjs`). |
| Archive sequences rarely cover the same sky on ≥ 3 nights | Coverage is computed from the true exposure **`s_region` polygons** on a 1′ grid, not from field centres. |
| Bandwidth | Only **SODA cutouts** (`caom2ops/sync`, a few MB per frame) are downloaded, never full MEFs. |
| Cosmic rays and single-frame artefacts | **Drop-max (leave-one-out) scoring:** every detection must survive removal of its brightest frame. |
| Tracks grazing stars and galaxies | **Static-source veto** against PS1 DR2 + Gaia. Nights where the track passes within R(mag) of a catalogued source are dropped, LOO is recomputed from the clean nights, and at least 2 clean nights are required. |
| Unknown false-alarm rate | **Null test:** epochs are shuffled (seeded), the full search is rerun and the false alarms are counted. **Self-test:** synthetic KBO and P9 are injected into real pixels before templating. |
| P9 may sit beyond 750 AU | Scan C extended to **900 AU** (20.5% of the non-excluded population lies > 750 AU), costing +2% trials. |

---

## Results so far

### 1. CFHT archive inventory: [`results/cfht_inventory_ecliptic20.json`](results/cfht_inventory_ecliptic20.json)

All calibrated MegaPrime exposures ≥ 60 s within |β| ≤ 20° (CADC ObsCore, December 2026):

| Exposures | Fields (~1°) | Sky with intra-night motion sequences | Sky with multi-year coverage |
|---:|---:|---:|---:|
| 159 774 | 14 786 | 1 257 deg² | 2 029 deg² |

### 2. Planet Nine probability ranking: [`results/p9_cfht_ranking.md`](results/p9_cfht_ranking.md)

The Brown & Batygin reference population v3.0 (100 000 synthetic P9, doi:[10.22002/8fjad-x7y61](https://doi.org/10.22002/8fjad-x7y61))
is propagated to the epoch of every CFHT area. Members flagged as detectable by ZTF, DES or PS1 are removed, leaving
21 740 non-excluded members (distance p5/p50/p95 = 289/552/1035 AU, V p50 = 22.0). The ranking counts the members
inside each area that are brighter than its depth limit.

- **806** areas with ≥ 3 nights within 7 days, plus 2 482 areas with ≥ 2 nights.
- Taken together, all independent ≥ 3-night CFHT areas hold **≤ 4.9%** of the non-excluded population
  (≥ 2 nights: ≤ 16.4%). That is a real, if modest, share of parameter space that no other survey has excluded.

| # | Band | RA / Dec | Nights | deg² | r_lim | P9 mass % |
|---|---|---|---|---:|---:|---:|
| 3 | r | 52.2 / +2.1 | 2020-10-16..19 (3 n) | 5.6 | 24.8 | 0.19 ± 0.03 |
| 4 | r | 53.4 / +3.6 | 2020-08-14..19 (6 n) | 3.4 | 24.7 | 0.19 ± 0.03 |
| 5 | r | 51.2 / −0.9 | 2020-11-07..12 (3 n) | 11.1 | 25.0 | 0.18 ± 0.03 |
| 6 | r | 91.8 / +22.6 | 2019-09-02..10 (4 n) | 1.8 | 24.2 | 0.17 ± 0.03 |
| 7 | r | 52.5 / +14.1 | 2022-10-29..31 (3 n) | 4.1 | 25.0 | 0.15 ± 0.03 |
| 8 | r | 277.6 / −21.1 | 2010-09-02..08 (7 n) | 2.9 | 25.0 | 0.15 ± 0.03 |

Ranks #1 and #2 (2019-01) span 9–13 days, which is too long for a ≤ 7-day Scan C arc, so ranks #3–#8 form the
production queue.

### 3. Sensitivity on synthetic CFHT-like frames: [`results/slow_mover/report_loo.txt`](results/slow_mover/report_loo.txt)

`test_slow_mover.mjs` builds 12 frames over 3 nights (0.25″/px, FWHM 3.5 px, static stars), injects the mover
*before* templating as in real data, and runs the production scanner unchanged. Recovered distance is within ~3%.

| r mag | 480 AU | 750 AU | 850 AU | 900 AU |
|---:|:---:|:---:|:---:|:---:|
| 23.5 | ✅ 25σ | ✅ 28σ | ✅ 29σ | ✅ 27σ |
| 24.0 | ✅ 15σ | ✅ 18σ | ✅ 19σ | ✅ 17σ |
| 24.3 | ✅ 11σ | ✅ 14σ | ✅ 15σ | ✅ 13σ |
| 24.6 ¹ | — | ✅ 11σ | ✅ 12σ | ✅ 10σ |
| 25.0 | — | — | — ¹ | — |

LOO SNR, leave-own-night-out templates, default gates. ¹ Gate variant B (looser per-night gates); at r = 25.0
variant B recovers only the 850 AU case (8.6σ). Even an ideal template recovers nothing at r ≥ 25.0, so the
**limit is r ≈ 24.3–24.6 for a 12 × 60 s sequence**.

### 4. Stage 1 pilot on real data: CFHT 2015-10-15/18/19, RA 81.4° Dec +11.4° (r)

[`results/cfht_p9s1_*_catalog.json`](results/): 64 tiles of 4′×4′ (29 with ≥ 3-night overlap), 12 exposures,
~687 000 trial orbits per run, 5 null-test seeds × 2 gate settings.

- **Default gates:** 0 detections. Null test: Scan C 0 false alarms, Scan B ~0.01–0.02 per tile.
- **Gate variant B:** 1 Scan C candidate, **C-1** (tile `CFHT_T2_2`, ~516 AU, r ≈ 24.5, LOO 6.5σ).
  PS1 shows the track passing 1.0″ from an r = 19.8 star on night 2 and 0.7″ from an r = 23.6 source on night 3,
  so C-1 is almost certainly an artefact. This case motivated the static-source veto: its test case uses exactly
  this geometry, which leaves fewer than 2 clean nights, so the veto rejects the track. A re-run on real cutouts is pending.
- Variant B (`--gate-night2=1.5 --gate-night3=1.0 --coarse-thresh-c=5.6 --min-loo-c=5.8`) gains ~0.3–0.4 mag
  in depth and is the production setting.

### Next

1. Self-test on real pixels with the new templates and veto (P9 at ~480 and ~850 AU).
2. Production scans of ranked areas #4, #6, #8, #7, #3 and #5, in sessions of ≤ 4 h (`stage2_run.mjs --max-hours=4`, resumable).
3. Any surviving candidate: epoch-blink against older CFHT and PS1 (`cfht_epoch_blink.mjs`), then follow-up.

---

## Quick start

Requires **Node.js 18+**. Nothing to install.

```bash
# Offline tests (≈ 5 min, no network)
npm test

# 1. Archive inventory (CADC TAP; cached under data/cfht_inventory/)
node cfht_inventory.mjs --max-ecl-lat=20 --name=ecliptic20
node cfht_inventory.mjs --ra-min=73 --ra-max=93 --dec-min=9 --dec-max=15 --coverage --year=2015

# 2. Rank areas by Planet Nine probability
#    needs data/p9_reference_population/reference_population.csv from CaltechDATA (doi:10.22002/8fjad-x7y61)
node p9_cfht_ranking.mjs --fetch          # --fetch caches the s_region polygons from CADC TAP

# 3. Scan one area: plan first, then run in resumable ≤ 4 h sessions
node stage2_run.mjs --box=51.9,54.45,2.5,4.7 --dates=2020-08-14..2020-08-20 --prefix=cfht_p9s2020 --dry-run
node stage2_run.mjs --box=51.9,54.45,2.5,4.7 --dates=2020-08-14..2020-08-20 --prefix=cfht_p9s2020 --max-hours=4

# Single field, with injection self-test or null test
node cfht_area_a_hunter.mjs --ra=81.515 --dec=11.495 --band=r --date-min=2015-10-14 --date-max=2015-10-20 \
     --grid=8 --max-frames=12 --self-test --prefix=cfht_selftest
#   add --null-test --null-seed=1 to measure false alarms on shuffled epochs

# 4. Epoch-blink follow-up of candidates
node cfht_epoch_blink.mjs --catalog=results/<prefix>_catalog.json --top=15
```

Outputs go to `./results/` (or `$PLANET9_OUT_DIR`), and downloaded pixels go to `data_<prefix>/` (gitignored).

### Archive access etiquette

- TAP queries are chunked by RA and cached on disk, so a re-run does not hit CADC again.
- Pixels come only from SODA cutouts (`CIRCLE` around each tile). Full MEF files are never downloaded.
- On HTTP 5xx the runner backs off and waits instead of retrying aggressively.

---

## Repository layout

### CFHT / Planet Nine pipeline (active)

| File | Role |
|---|---|
| `cfht_inventory.mjs` | CADC ObsCore inventory of MegaPrime exposures; motion/multi-year field rating; `--coverage` = true multi-night overlap from `s_region`. |
| `p9_cfht_ranking.mjs` | Ranks multi-night CFHT areas by the non-excluded Brown & Batygin P9 population inside them. |
| `stage2_run.mjs` | Tiles a box into chunks, runs `cfht_area_a_hunter` in parallel, resumable, periodic null tests, `--max-hours`. |
| `cfht_area_a_hunter.mjs` | SODA cutouts → TPV/TAN reprojection → Gaia astrometry, ZP and seeing cuts → leave-own-night-out templates → scan. `--self-test`, `--null-test`. |
| `wild_scan_run.mjs` | Blind 3D shift-and-stack orbit search (Scan B 30–120 AU, Scan C 130–900 AU), LOO scoring, vetting gates, static-source veto, SkyBoT. |
| `cfht_epoch_blink.mjs` | Candidate check against older CFHT epochs and the PS1 static stack. |
| `followup_stamps.mjs` | Postage-stamp boards along a candidate's predicted track. |

### Tests (offline, assert-based)

| File | Checks |
|---|---|
| `test_slow_mover.mjs` | 480–900 AU recovery through the real templating + scanner (`--report` = full matrix). |
| `test_static_veto.mjs` | PS1/Gaia veto geometry and clean-night LOO. |
| `test_cfht_inventory.mjs` | `s_region` coverage counting. |
| `test_decam_cfht_fixes.mjs`, `test_ps1_fixes.mjs`, `test_rubin_fixes.mjs`, `test_sim_fixes.mjs` | Regression tests for the audit fixes (frames, ephemeris, SkyBoT failure handling, epoch-blink logic). |

### Earlier experiments (kept for reference)

Before focusing on CFHT, the project prototyped the same scanner on other data:
Pan-STARRS1 warps (`fetch_option_b.mjs`, `option_b_shift_and_stack.mjs`, `blind_scanner_v1.mjs`, `wild_scan_fetch.mjs`, `mosaic_scan.mjs`),
DECam / NOIRLab archive with a pure-JS RICE_1 decompressor (`decam_scan_fetch.mjs`, `decam_v5_archive.mjs`),
Rubin alerts via Fink (`rubin_nox_linker.mjs`), Gaia DR4 microlensing feasibility (`probe_schema.mjs`, `feasibility_sim.mjs`)
and orbital-clustering studies (`etno_*.mjs`, `nox_nbody_constraints.mjs`, `survey_ledger.mjs`).

> [!IMPORTANT]
> An audit of the pipeline (branch `bugfix/01`) found errors that invalidated **all earlier published results**:
> SkyBoT query failures reported as "uncataloged", self-test injections leaking into catalogs, an ICRS vs.
> equinox-of-date frame mix-up, non-linearized PS1 pixels, an under-sampled Scan C grid, and hard-coded summary counts.
> Those results, including the Rubin "XMM-KBO" candidates and the MPC submission drafts, have been **withdrawn and
> removed**. The code fixes are covered by the regression tests above. Only the CFHT results listed in this README stand.

---

## Known limitations

- Depth limits per area in the ranking are modelled from exposure time, not measured. Fewer than ~30 reference orbits per area means Poisson errors of ~15%.
- A 4-day arc constrains distance only weakly (`distRangeAU`). Real orbits need a follow-up epoch.
- The trial budget (25 000 per scan) is complete for arcs ≲ 7 d. Longer arcs need `--max-trials-*` raised.
- The matched-filter kernel is fixed (σ = 1.9 px, ~8% SNR loss on CFHT), and the Gaia-G zero point has no colour term.
- The null test (shuffled epochs) does not probe static-source artefacts. The PS1/Gaia veto covers those.

## Data & acknowledgements

Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA, at the
Canada-France-Hawaii Telescope (CFHT), which is operated by the National Research Council (NRC) of Canada,
the Institut National des Sciences de l'Univers of the Centre National de la Recherche Scientifique (CNRS) of France,
and the University of Hawaii. This research used the facilities of the **Canadian Astronomy Data Centre** operated
by the National Research Council of Canada with the support of the Canadian Space Agency.

Also uses: Gaia (ESA), Pan-STARRS1 DR2 (MAST), IMCCE SkyBoT, and the Planet Nine reference population of
Brown & Batygin (2021, AJ 162, 219; 2022, AJ 163, 102).

## License

MIT, see [LICENSE](LICENSE).
