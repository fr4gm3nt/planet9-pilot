> **NIE WYSYŁAĆ — wyniki sprzed bugfix/01 nieważne, status nieskatalogowany niezweryfikowany.**

# MPC & Rubin SARC Submission Packages (`planet9-pilot`)

> [!WARNING]
> **DO NOT SUBMIT — invalidated by the `bugfix/01` audit (2026-12-08).** These packages were produced by code with known cardinal bugs:
> a failed SkyBoT query was reported as "uncataloged", the Earth ephemeris was in the equinox-of-date frame instead of ICRS (~0.37° rotation, ~0.35″ orbit-fit RMS bias),
> no false-alarm rate was measured, several W84 precovery measurements have SNR < 4 and intra-night scatter ~2–3× the quoted errors, and the W84 positions were
> measured at Rubin-predicted locations (not independent). No committed script reproduces these files. Re-run the fixed pipeline, re-verify against SkyBoT/MPChecker,
> and regenerate before any submission.

> **Generated:** `2026-12-07` | **Objects:** `4` uncataloged TNOs (`XMM-KBO-5` ★ Detached Outer TNO `a=96.7 AU, q=40.0 AU`, `XMM-KBO-2`, `XMM-KBO-1`, `XMM-KBO-4`)
> **All timestamps:** strict **UTC** (`DECam MJD-OBS + EXPTIME/2`; `Rubin midpointMjdTai - 37.0s = UTC`).
> **Zero catalog matches** verified across 2024, 2025 & 2026 in IMCCE SkyBoT, Harvard MPC `MPChecker` (`V < 26.0`), MPC `Distant.txt`, MPC `itf.txt.gz`, Fink (`ssObjectId=0`), and `sso.fullnode.pro`.

## Summary of Exposure-Level Validated Orbits (6-Body JPL DE441 N-Body RK4)

| Object | `trkSub` | Obs (`W84` + `X05`) | `W84`-Only 2-Opp Arc / RMS (`a`, `q`) | Full 3-Opp Arc / RMS | `a` (AU) | `e` | `q` (AU) | `Q` (AU) | `i` | `ϖ` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **XMM-KBO-1** | `P9XK001` | `12` + `12` | `315.1d` / `0.0919"` (`46.391`, `34.413`) | **`756.9d` / `0.1082"`** | **`45.76`** | `0.2299` | **`35.239`** | `56.3` | `18.54°` | `81.29°` |
| **XMM-KBO-2** | `P9XK002` | `12` + `8` | `387.1d` / `0.2431"` (`57.785`, `34.933`) | **`792.9d` / `0.2089"`** | **`57.726`** | `0.3949` | **`34.932`** | `80.5` | `17.58°` | `28.74°` |
| **XMM-KBO-4** | `P9XK004` | `13` + `6` | `384d` / `0.2356"` (`41.588`, `40.907`) | **`818.8d` / `0.2213"`** | **`41.681`** | `0.0378` | **`40.106`** | `43.3` | `19.35°` | `291.92°` |
| **XMM-KBO-5** ★ | `P9XK005` | `18` + `5` | `357.1d` / `0.2923"` (`96.703`, `39.941`) | **`789.9d` / `0.2739"`** | **`96.701`** | `0.5866` | **`39.973`** | `153.4` | `24.72°` | `15.37°` |

## Two Ready-to-Use Submission Tracks

### Track A — Pure Archival DECam (`W84` Only, 2 Oppositions `2024 + 2025`)
* **Files:** `xmm_kbo_5_W84_2opp_ADES.psv` (and `xmm_kbo_1/2/4`, plus `ALL4_W84_2opp_ADES.psv` + `*_MPC80.txt`)
* **Why this track is special:** Contains **zero Rubin `X05` observations** — 100% independent measurements from public NOIRLab DECam InstCal images across **2 oppositions (`315–387 days`, `10–18` exposures each)**! Does **not** require Rubin SARC sign-off and can be validated directly in Project Pluto **Find_Orb** and submitted directly to the MPC via [`https://minorplanetcenter.net/submit_psv`](https://minorplanetcenter.net/submit_psv) (after replacing `<YOUR_FULL_NAME>`).

### Track B — Full 3-Opposition (`W84` DECam 2024–2025 + `X05` Rubin 2026, `757–819 days`)
* **Files:** `xmm_kbo_5_FULL_3opp_W84_X05_ADES.psv` (and `xmm_kbo_1/2/4`, plus `ALL4_FULL_3opp_W84_X05_ADES.psv` + `*_MPC80.txt`)
* **Rubin SARC Rule (Dec 1, 2026):** Any MPC submission containing Rubin `X05` astrometry must be vetted/routed through Rubin's SARC workflow ([`https://lsst-ssp.github.io/sarc-guidance`](https://lsst-ssp.github.io/sarc-guidance)). **`XMM-KBO-5`** (`a = 96.7 AU, q = 40.0 AU, Q = 153.4 AU` Detached Outer TNO with 3-opposition archival linkage) fits the *high-value / unusual TNO* priority category.

## Pre-Submission Checklist (3 Steps)
1. **Replace `<YOUR_FULL_NAME>`** in the `# submitter` and `# measurers` headers of the `.psv` file(s) with your real name (MPC format: e.g. `J. Kowalski`).
2. **Independent Orbit & Format Check (Recommended):** Paste the `.psv` or `_MPC80.txt` into Project Pluto's online **Find_Orb** (`https://www.projectpluto.com/fo.htm`) or run MPC's ADES validator (`ades-master`) to double-check zero syntax errors and confirm sub-`0.2"` residuals.
3. **Choose your submission path:**
   * Submit Track A (`W84` 2-opposition) directly to MPC (`https://minorplanetcenter.net/submit_psv`), **OR**
   * Submit Track B (`W84 + X05` 3-opposition, especially `XMM-KBO-5`) via Rubin SARC (`https://lsst-ssp.github.io/sarc-guidance`). *(Do not submit the exact same `W84` observations twice without referencing the assigned provisional designation!)*
