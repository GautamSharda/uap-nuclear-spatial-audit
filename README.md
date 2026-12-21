# Do UAP Sightings Cluster Around US Nuclear Facilities? A 151,950-Report Spatial-Baseline Audit

**Authors:** Gautam Sharda ([`@GautamSharda`](https://github.com/GautamSharda), `me@gautamsharda.com`) & Neon (Antigravity, Google DeepMind)  
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+ Stdlib Only](https://img.shields.io/badge/Python-3.9%2B%20stdlib%20only-green.svg)](scripts/)

A zero-dependency, 100%-offline-reproducible spatial audit testing whether public **NUFORC UAP sightings** cluster disproportionately around US nuclear power plants and nuclear weapons/ICBM/DOE sites across **151,950 contiguous-US reports**, **3,109 US Census counties**, and **14,417 cities**.

- **Full Technical Paper:** [`paper/manuscript.md`](paper/manuscript.md)
- **Related Suite:** [`dasch-pre-sputnik-replication`](https://github.com/GautamSharda/dasch-pre-sputnik-replication) · [`gcp-rng-audit`](https://github.com/GautamSharda/gcp-rng-audit) · [`eeg-presentiment-audit`](https://github.com/GautamSharda/eeg-presentiment-audit) · [`lst-precognition-audit`](https://github.com/GautamSharda/lst-precognition-audit) · [`sealed-psi-benchmark`](https://github.com/GautamSharda/sealed-psi-benchmark)

---

## Summary

**The claim:** A widely repeated UAP finding—and raw dot-map pattern—is that sightings cluster `2–3×` more densely near nuclear power plants, ICBM silo fields, nuclear weapons bases, and DOE labs than across the US as a whole.

**The catch:** Nuclear plants sit near population centers and river valleys, while military bases sit inside busy aviation corridors. Comparing nuclear sites against empty desert/farmland measures **where people and airplanes live**, not nuclear attraction.

**What we did:** Across **two independent NUFORC vintages** (`87,442` reports through 2023 + `64,508` historical 1949–2014 reports), we ran four baseline-controlled tests:
1. Naive land-area density (reproducing the `2.21×–2.85×` raw map illusion);
2. 1-to-1 population- & region-matched **58 US commercial nuclear plants** vs. `512` non-nuclear `≥ 500 MW` power plants;
3. 1-to-1 population- & region-matched **18 US nuclear weapons / ICBM / DOE sites** vs. `60` non-nuclear US military airbases + exact distance-decay rings (`0–15 km`, `15–30 km`, `30–50 km`, `50–100 km`);
4. Full **3,109-county regressions** (Quasi-Poisson + HC1 OLS log-rate controlling for population, land area, airport density, coordinates, and state fixed effects) with leave-one-site-out diagnostics.

---

## Headline Results

| Test | Comparison | Rate Ratio (2023 / 2019) | Plain-English Verdict |
|---|---|---|---|
| **Naive Uncontrolled Land Density (`50 km`)** | Nuclear plants / Weapons vs. US land | `2.45×` / `2.85×` | Reproduces the raw dot-map illusion |
| **Matched Nuclear Power Plants (`30 km` / `50 km`)** | `58` nuclear vs. matched `≥500 MW` plants | **`1.03×`** (`p=0.41`) / **`1.06×`** (`p=0.21`) | **Null** (`2019`: `0.94×` / `1.00×`) |
| **Matched Nuclear Weapons Sites (`30 km` / `50 km`)** | `18` weapons/DOE vs. matched mil airbases | **`0.67×`** (`p=0.91`) / **`1.09×`** (`p=0.32`) | **Null** (`2019`: `0.68×` / `1.28×`) |
| **Close-In Distance Rings (`0–15 km` / `15–30 km`)** | Weapons sites vs. matched military bases | **`1.03×`** / **`0.99×`** | **Zero close-in nuclear excess** |
| **3,109-County HC1 OLS Log-Rate** | State FE + Pop + Area + Airports | Plants **`1.01×`** (`p=0.95`) · Weapons **`1.04×`** (`p=0.75`) | **Null nationwide** |
| **The "Seattle/Kitsap Single-Site Trap"** | Leave-one-site-out 3,109-county GLM | `1.193×` → **`0.787×`** dropping Kitsap-Bangor | **1 site (`32 km` from NUFORC's Seattle HQ) flips the national GLM!** |

### Fair Caveat
This study audits **public civilian NUFORC self-reports**. It shows that civilian UAP sighting maps do not exhibit a nuclear-proximity excess once population, aviation corridors, and NUFORC's historic Seattle reporting hub are controlled—it cannot assess classified military radar tracks or restricted-airspace ICBM silo incidents (e.g., Robert Hastings' witness testimonies).

---

## Figure

![Study 4 Figure](figures/fig4_uap_nuclear_audit.png)

---

## Reproducing Everything (100% Offline From Raw CSVs!)

Every raw dataset (`ufo_sightings_2023.csv`, `ufo_sightings_2019.csv`, US Census 2023 counties & cities, WRI Global Power Plant Database, OurAirports) is included in `data/`, and the entire pipeline runs with **zero external Python packages**:

```bash
# 1. Verify archived results & invariants offline
python3 -m unittest discover -s tests -v

# 2. Re-run the full 151,950-report, 3,109-county spatial audit from raw CSVs (~15 seconds):
python3 scripts/01_uap_nuclear_audit.py
```

---

## Citation

See [`CITATION.cff`](CITATION.cff). Uses public data from **NUFORC**, **US Census Bureau (2023 Gazetteer & Population Estimates)**, **World Resources Institute Global Power Plant Database**, and **OurAirports**.
