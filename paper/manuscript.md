# Do UAP Sightings Cluster Around US Nuclear Facilities? A Matched-Facility & 3,109-County Spatial-Baseline Audit Across 151,950 Geocoded NUFORC Reports (1949–2023)

**Authors:** Gautam Sharda (`me@gautamsharda.com`) & Neon (Antigravity)  
**Data Analyzed:** Two independent geocoded NUFORC vintages (`87,442` contiguous-US sightings through 2023 + `64,508` historical 1949–2014 sightings), `3,109` US Census 2023 counties (`332.75M` population, `7.66M km²`), `14,417` city-level coordinates & populations (`places_2023.csv`), `58` US commercial nuclear power plants vs. `512` `≥ 500 MW` non-nuclear power plants (WRI GPPD), and `18` US nuclear weapons bases / ICBM fields / DOE labs vs. `60` verified non-nuclear US military airbases (OurAirports).

![Study 4 Figure](../figures/fig4_uap_nuclear_audit.png)

---

## Abstract

A central empirical claim in UAP disclosure discourse is that unidentified aerial sightings cluster disproportionately around nuclear weapons bases, ICBM silo fields, DOE labs, and commercial nuclear power plants. Naive geographic dot maps indeed show **`2.21×–2.85×`** more sightings per km² within `30–50 km` of nuclear sites than the US land average. However, nuclear plants sit near population centers and river corridors, while military bases sit inside busy aviation corridors. Conducting four independent baseline-controlled spatial tests across **`151,950`** contiguous-US NUFORC reports yields a decisive result:

1. **Commercial Nuclear Power Plants (`N = 58` vs. 1-to-1 Population- & Region-Matched `≥ 500 MW` Fossil/Hydro Plants):** Using exact city-level population denominators (eliminating county-centroid misallocation), the naive `2.21×–2.45×` spatial excess collapses completely to null: **`RR = 1.029`** (`p = 0.411`) at `30 km` and **`1.059`** (`p = 0.210`) at `50 km` on NUFORC-2023, and **`0.944`** (`p = 0.705`) / **`0.998`** (`p = 0.519`) on historical NUFORC-2019. County-level Quasi-Poisson GLM with state fixed effects (`N = 3,109`) gives **`IRR = 1.050 (p = 0.442)`** (and unweighted HC1 log-rate OLS **`1.005, p = 0.953`**).
2. **US Nuclear Weapons Bases, ICBM Fields & DOE Labs (`N = 18` vs. 1-to-1 Matched Non-Nuclear Military Airbases):** Naive `2.62×–2.85×` spatial excess collapses under city-population & region matching to **`RR = 0.674` (`p = 0.911`) at `30 km`** and **`1.088` (`p = 0.316`) at `50 km`** (`0.677` and `1.278, p = 0.165` in 2019). Exact matched comparisons show near-identical per-capita rates (e.g., Kitsap-Bangor `92.5/100k` vs. McChord AFB `86.1/100k`; Livermore `27.0` vs. Miramar MCAS `35.7`; Kirtland/Sandia `60.1` vs. Davis-Monthan AFB `65.2`; Offutt `33.2` vs. McConnell AFB `33.6`; Vandenberg `42.9` vs. Edwards AFB `37.4`).
3. **Flat Distance-Decay Gradient (`0–100 km` Annuli):** A real point-source attraction produces a steep peak closest to the site. Around the 18 nuclear weapons/DOE sites vs. matched military airbases, exact city-population-normalized rates are completely flat inside `30 km`: **`1.03×` at `0–15 km`** (`36.9 vs 35.8 / 100k`), **`0.99×` at `15–30 km`** (`46.6 vs 47.0 / 100k`), and **`0.77×` at `30–50 km`** (`55.6 vs 72.6 / 100k`).
4. **Forensic Discovery — The "Seattle / Kitsap-Bangor Single-Site Trap":** Even in a 3,109-county Quasi-Poisson GLM controlling for population, area, airport density, coordinates, and 48 state fixed effects, nuclear weapons sites initially appear **`+19.3%` elevated (`IRR = 1.193, p = 0.0087`; structured shapes `1.274, p = 0.0007`)** while unweighted HC1 log-rate OLS shows **`1.043 (p = 0.745)`**. Leave-one-site-out diagnostics pinpoint the exact cause: **dropping ONE single site—Naval Base Kitsap-Bangor (`32 km` across Puget Sound from Seattle, historic headquarters of NUFORC itself!)—flips the national Quasi-Poisson `IRR` from `1.193` down to `0.787` (`p = 0.0033`)**, whereas dropping any of the other 17 sites leaves `IRR = 1.18–1.22` (and dropping Livermore's low-reporting Bay Area flips it to `1.82`). Count-weighted Poisson GLMs are hyper-sensitive to single high-population metro reporting hubs!

---

## Summary Table

| Test & Facility Class | Naive vs US Land | 2023 Matched / Adjusted Ratio | 2019 Historical Ratio | $p$-value (2023) | Verdict |
|---|---:|---:|---:|---:|---|
| Nuclear Power Plants (`30 km`, $N=58$) | `2.21×` | `1.029×` | `0.944×` | `0.411` | **Null** |
| Nuclear Power Plants (`50 km`, $N=58$) | `2.45×` | `1.059×` | `0.998×` | `0.210` | **Null** |
| Nuclear Weapons / DOE Sites (`30 km`, $N=18$) | `2.62×` | `0.674×` | `0.677×` | `0.911` | **Null (lower)** |
| Nuclear Weapons / DOE Sites (`50 km`, $N=18$) | `2.85×` | `1.088×` | `1.278×` | `0.316` | **Null** |
| Proximity Ring `0–15 km` (Weapons vs Mil) | — | `1.031×` | — | — | **No inner peak** |
| Proximity Ring `15–30 km` (Weapons vs Mil) | — | `0.990×` | — | — | **Dead flat** |
| 3,109-County HC1 OLS Log-Rate: Plants / Weapons | — | `1.005× / 1.043×` | — | `0.953 / 0.745` | **Null** |
| 3,109-County Quasi-Poisson: Drop Kitsap-Bangor | — | `1.193× → 0.787×` | — | `0.0033` | **Single-metro artifact** |

---

## Essential Caveat
This study tests **public civilian self-reported sightings (NUFORC)**. It cannot evaluate classified military radar tracks, restricted-airspace intrusions, or ICBM launch-control security logs (e.g., Malmstrom 1967), which occur inside controlled military airspace inaccessible to civilian observers.
