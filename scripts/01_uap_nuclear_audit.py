#!/usr/bin/env python3
"""
Study 4: UAP Sightings vs. Nuclear Facilities — A Matched-Facility & County-Level
Spatial-Baseline Audit Across 160,000+ Geocoded NUFORC Reports (1949-2023)

Authors: Gautam Sharda (me@gautamsharda.com) & Neon (Antigravity)
Zero third-party dependencies (Python 3.9+ stdlib only).

Four independent tests on BOTH NUFORC-2023 (N=96,429) and historical NUFORC-2019 (N=80,332):
  1. Naive spatial sighting density (<25 km, <50 km) vs. contiguous US land baseline
  2. Exact US Census population-normalized rate (sightings per 100k residents)
  3. 1-to-1 Matched-Facility Paired Permutation Tests:
     (a) US Commercial Nuclear Power Plants vs. Pop- & Region-Matched Non-Nuclear >=500 MW Power Plants
     (b) US Nuclear Weapons Bases / ICBM Fields / DOE Labs vs. Pop- & Region-Matched Non-Nuclear Military Airbases
  4. Full Contiguous-US County-Level Poisson/NB-style IRLS + OLS Log-Rate GLM (N ~ 3,108 counties)
     controlling for log(population), log(land_area), airport/airbase density, latitude, longitude,
     and state fixed effects, plus distance-decay rings, Pre- vs Post-Starlink, and Shape stratifications.
"""
import csv
import json
import math
import os
import random
import re
import statistics
import zipfile
from collections import defaultdict

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

CONTIG_STATES = {
    "AL","AZ","AR","CA","CO","CT","DE","DC","FL","GA","ID","IL","IN","IA","KS","KY",
    "LA","ME","MD","MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ","NM","NY","NC",
    "ND","OH","OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA","WV","WI","WY"
}

# Authoritative US Nuclear Weapons Bases, ICBM Fields, Strategic Sub/Bomber Bases, and DOE Weapons Labs/Production Sites
NUCLEAR_WEAPONS_SITES = [
    ("Malmstrom AFB (ICBM Wing)", "MT", 47.5053, -111.1833, "ICBM"),
    ("Minot AFB (ICBM + B-52)", "ND", 48.4156, -101.3580, "ICBM"),
    ("F.E. Warren AFB (ICBM Wing)", "WY", 41.1456, -104.8622, "ICBM"),
    ("Whiteman AFB (B-2 Nuclear)", "MO", 38.7303, -93.5479, "Bomber"),
    ("Barksdale AFB (B-52 Nuclear)", "LA", 32.5018, -93.6627, "Bomber"),
    ("Kirtland AFB / Sandia Labs", "NM", 35.0402, -106.6090, "Weapons/Lab"),
    ("Naval Base Kitsap-Bangor (SSBN)", "WA", 47.7278, -122.7128, "SSBN"),
    ("Naval Sub Base Kings Bay (SSBN)", "GA", 30.7959, -81.5594, "SSBN"),
    ("Offutt AFB (STRATCOM)", "NE", 41.1183, -95.9125, "STRATCOM"),
    ("Vandenberg SFB (ICBM Test)", "CA", 34.7328, -120.5681, "Test"),
    ("Nevada National Security Site", "NV", 37.1167, -116.0500, "Test"),
    ("Los Alamos National Lab", "NM", 35.8441, -106.2872, "DOE Lab"),
    ("Lawrence Livermore National Lab", "CA", 37.6860, -121.7095, "DOE Lab"),
    ("Pantex Nuclear Weapons Plant", "TX", 35.3125, -101.5592, "DOE Prod"),
    ("Oak Ridge / Y-12 Complex", "TN", 35.9860, -84.2597, "DOE Prod"),
    ("Savannah River Site", "SC", 33.2490, -81.6760, "DOE Prod"),
    ("Hanford Site", "WA", 46.5507, -119.4890, "DOE Legacy"),
    ("Idaho National Laboratory", "ID", 43.5200, -112.9400, "DOE Lab"),
]

# Strict regex for genuine US military airbases (word boundaries prevent "Banas"/"Las Arenas" false matches)
NON_NUCLEAR_MIL_RE = re.compile(
    r"\b(air force base|afb|naval air station|nas|army airfield|marine corps air station|mcas|joint base|space force base)\b",
    re.I,
)


def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0088
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = p2 - p1
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp * 0.5) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl * 0.5) ** 2
    return 2.0 * r * math.asin(min(1.0, math.sqrt(a)))


class GridIndex:
    """Fast 1-degree spatial hash for rapid radius queries (zero external deps)."""
    def __init__(self, items):
        self.cells = defaultdict(list)
        for it in items:
            lat, lon = it[0], it[1]
            self.cells[(int(math.floor(lat)), int(math.floor(lon)))].append(it)

    def within_km(self, lat, lon, radius_km):
        dlat = int(math.ceil(radius_km / 111.0)) + 1
        cosl = max(0.2, math.cos(math.radians(lat)))
        dlon = int(math.ceil(radius_km / (111.0 * cosl))) + 1
        clat, clon = int(math.floor(lat)), int(math.floor(lon))
        out = []
        for i in range(clat - dlat, clat + dlat + 1):
            for j in range(clon - dlon, clon + dlon + 1):
                for it in self.cells.get((i, j), ()):
                    d = haversine_km(lat, lon, it[0], it[1])
                    if d <= radius_km:
                        out.append((d, it))
        return out

    def nearest(self, lat, lon, max_deg=4):
        clat, clon = int(math.floor(lat)), int(math.floor(lon))
        best_d = 1e18
        best_it = None
        for r in range(1, max_deg + 1):
            for i in range(clat - r, clat + r + 1):
                for j in range(clon - r, clon + r + 1):
                    for it in self.cells.get((i, j), ()):
                        d = haversine_km(lat, lon, it[0], it[1])
                        if d < best_d:
                            best_d = d
                            best_it = it
            if best_it is not None:
                return best_d, best_it
        return best_d, best_it


def solve_linear_system(A, b):
    """Gaussian elimination with partial pivoting (pure Python, exact for small p <= 65)."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            M[col][col] += 1e-8
            piv = col
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= div
        for r in range(n):
            if r != col and M[r][col] != 0.0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def invert_matrix(A):
    n = len(A)
    M = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-12:
            M[col][col] += 1e-8
            piv = col
        M[col], M[piv] = M[piv], M[col]
        div = M[col][col]
        for j in range(2 * n):
            M[col][j] /= div
        for r in range(n):
            if r != col and M[r][col] != 0.0:
                fac = M[r][col]
                for j in range(2 * n):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n:] for i in range(n)]


def fit_ols_hc1(X, y, names):
    """OLS with White HC1 heteroskedasticity-robust standard errors."""
    n = len(y)
    p = len(X[0])
    XtX = [[0.0] * p for _ in range(p)]
    Xty = [0.0] * p
    for i in range(n):
        xi = X[i]
        yi = y[i]
        for a in range(p):
            xa = xi[a]
            if xa == 0.0:
                continue
            Xty[a] += xa * yi
            row_a = XtX[a]
            for b in range(a, p):
                row_a[b] += xa * xi[b]
    for a in range(p):
        for b in range(a):
            XtX[a][b] = XtX[b][a]
    beta = solve_linear_system(XtX, Xty)
    invXtX = invert_matrix(XtX)
    resid = [y[i] - sum(X[i][j] * beta[j] for j in range(p)) for i in range(n)]
    ybar = sum(y) / n
    sst = sum((yi - ybar) ** 2 for yi in y)
    sse = sum(r * r for r in resid)
    r2 = 1.0 - sse / sst if sst > 0 else 0.0

    # HC1 sandwich: (X'X)^-1 (sum e_i^2 x_i x_i') (X'X)^-1 * n/(n-p)
    meat = [[0.0] * p for _ in range(p)]
    scale = n / max(1, n - p)
    for i in range(n):
        e2 = resid[i] * resid[i] * scale
        xi = X[i]
        for a in range(p):
            xa = xi[a]
            if xa == 0.0:
                continue
            w = e2 * xa
            row_a = meat[a]
            for b in range(a, p):
                row_a[b] += w * xi[b]
    for a in range(p):
        for b in range(a):
            meat[a][b] = meat[b][a]

    # Diagonal of invXtX @ meat @ invXtX
    out = {"n": n, "p": p, "r2": round(r2, 4), "coefs": {}}
    for k in range(p):
        # v_k = sum_a sum_b inv[k][a] * meat[a][b] * inv[k][b]
        tmp = [sum(invXtX[k][a] * meat[a][b] for a in range(p)) for b in range(p)]
        vk = sum(tmp[b] * invXtX[k][b] for b in range(p))
        se = math.sqrt(max(1e-18, vk))
        z = beta[k] / se
        pval = math.erfc(abs(z) / math.sqrt(2.0))
        out["coefs"][names[k]] = {
            "beta": round(beta[k], 5),
            "irr_exp_beta": round(math.exp(beta[k]), 4),
            "se_hc1": round(se, 5),
            "z": round(z, 3),
            "p_two_sided": round(pval, 6),
        }
    return out


def fit_poisson_quasi(X, y, names, max_iter=25):
    """Quasi-Poisson IRLS GLM (handles overdispersion cleanly with Pearson dispersion phi)."""
    n = len(y)
    p = len(X[0])
    beta = [0.0] * p
    beta[0] = math.log(max(0.5, sum(y) / n))
    for _ in range(max_iter):
        XtWX = [[0.0] * p for _ in range(p)]
        XtWz = [0.0] * p
        for i in range(n):
            xi = X[i]
            eta = max(-15.0, min(15.0, sum(xi[j] * beta[j] for j in range(p))))
            mu = math.exp(eta)
            w = mu
            z_work = eta + (y[i] - mu) / mu
            for a in range(p):
                xa = xi[a]
                if xa == 0.0:
                    continue
                wa = w * xa
                XtWz[a] += wa * z_work
                row_a = XtWX[a]
                for b in range(a, p):
                    row_a[b] += wa * xi[b]
        for a in range(p):
            for b in range(a):
                XtWX[a][b] = XtWX[b][a]
        new_beta = solve_linear_system(XtWX, XtWz)
        diff = max(abs(new_beta[j] - beta[j]) for j in range(p))
        beta = new_beta
        if diff < 1e-6:
            break

    # Compute dispersion phi and HC/quasi-Poisson SEs
    XtWX = [[0.0] * p for _ in range(p)]
    pearson = 0.0
    for i in range(n):
        xi = X[i]
        eta = max(-15.0, min(15.0, sum(xi[j] * beta[j] for j in range(p))))
        mu = math.exp(eta)
        pearson += ((y[i] - mu) ** 2) / max(1e-9, mu)
        for a in range(p):
            xa = xi[a]
            if xa == 0.0:
                continue
            wa = mu * xa
            row_a = XtWX[a]
            for b in range(a, p):
                row_a[b] += wa * xi[b]
    for a in range(p):
        for b in range(a):
            XtWX[a][b] = XtWX[b][a]
    phi = pearson / max(1, n - p)
    inv_info = invert_matrix(XtWX)
    out = {"n": n, "p": p, "dispersion_phi": round(phi, 3), "coefs": {}}
    for k in range(p):
        se = math.sqrt(max(1e-18, phi * inv_info[k][k]))
        z = beta[k] / se
        pval = math.erfc(abs(z) / math.sqrt(2.0))
        out["coefs"][names[k]] = {
            "beta": round(beta[k], 5),
            "irr": round(math.exp(beta[k]), 4),
            "se_quasi": round(se, 5),
            "z": round(z, 3),
            "p_two_sided": round(pval, 6),
        }
    return out


def paired_perm_test(vals_a, vals_b, n_perm=10000, seed=20261220):
    """Exact sign-flip paired permutation test on per-100k rates (and median ratio)."""
    rng = random.Random(seed)
    diffs = [a - b for a, b in zip(vals_a, vals_b)]
    obs_mean = sum(diffs) / len(diffs)
    obs_med = statistics.median(diffs)
    ge_one = 0
    ge_two = 0
    for _ in range(n_perm):
        s = sum(d if rng.random() < 0.5 else -d for d in diffs) / len(diffs)
        if s >= obs_mean:
            ge_one += 1
        if abs(s) >= abs(obs_mean):
            ge_two += 1
    mean_a = sum(vals_a) / len(vals_a)
    mean_b = sum(vals_b) / len(vals_b)
    wins_a = sum(1 for d in diffs if d > 0)
    return {
        "n_pairs": len(diffs),
        "mean_treated": round(mean_a, 3),
        "mean_control": round(mean_b, 3),
        "median_treated": round(statistics.median(vals_a), 3),
        "median_control": round(statistics.median(vals_b), 3),
        "rate_ratio_means": round(mean_a / max(1e-9, mean_b), 4),
        "rate_ratio_medians": round(statistics.median(vals_a) / max(1e-9, statistics.median(vals_b)), 4),
        "mean_diff": round(obs_mean, 3),
        "median_diff": round(obs_med, 3),
        "treated_wins": wins_a,
        "p_perm_excess_one_sided": round((ge_one + 1) / (n_perm + 1), 5),
        "p_perm_two_sided": round((ge_two + 1) / (n_perm + 1), 5),
    }


def main():
    print("1. Loading US Census 2023 Counties + Gazetteer...")
    pop_by_geoid = {}
    state_by_geoid = {}
    region_by_state = {}
    with open(os.path.join(DATA, "census_pop23.csv"), encoding="latin-1") as f:
        for row in csv.DictReader(f):
            if row["SUMLEV"] == "050":
                geoid = row["STATE"].zfill(2) + row["COUNTY"].zfill(3)
                pop_by_geoid[geoid] = int(row["POPESTIMATE2023"])
                state_by_geoid[geoid] = row["STNAME"]
                region_by_state[row["STNAME"]] = row["REGION"]

    counties = []
    with zipfile.ZipFile(os.path.join(DATA, "census_gaz23.zip")) as z:
        with z.open(z.namelist()[0]) as f:
            hdr = f.readline().decode("latin-1").strip().split("\t")
            hdr = [h.strip() for h in hdr]
            for line in f:
                parts = line.decode("latin-1").strip().split("\t")
                rec = dict(zip(hdr, [p.strip() for p in parts]))
                st = rec["USPS"]
                if st not in CONTIG_STATES:
                    continue
                geoid = rec["GEOID"]
                pop = pop_by_geoid.get(geoid, 0)
                if pop <= 0:
                    continue
                lat = float(rec["INTPTLAT"])
                lon = float(rec["INTPTLONG"])
                area_km2 = float(rec["ALAND_SQMI"]) * 2.589988
                counties.append({
                    "geoid": geoid, "state": st, "name": rec["NAME"],
                    "pop": pop, "area_km2": max(1.0, area_km2),
                    "lat": lat, "lon": lon,
                    "uap_2023": 0, "uap_2019": 0,
                    "uap_pre_starlink": 0, "uap_post_starlink": 0,
                    "uap_structured": 0, "uap_lights": 0,
                })
    tot_us_pop = sum(c["pop"] for c in counties)
    tot_us_area = sum(c["area_km2"] for c in counties)
    print(f"   Loaded {len(counties)} contiguous US counties | pop={tot_us_pop:,} | land={tot_us_area:,.0f} km^2")
    county_idx = GridIndex([(c["lat"], c["lon"], i) for i, c in enumerate(counties)])

    print("2. Loading NUFORC 2023 (primary) and NUFORC 2019 (historical replication)...")
    places = {}
    place_pops = []
    with open(os.path.join(DATA, "places_2023.csv"), encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r["country_code"] == "US" and r["state"] in CONTIG_STATES:
                try:
                    lat, lon = float(r["latitude"]), float(r["longitude"])
                    pop_p = float(r["population"]) if r["population"] not in ("", "NA", None) else 0.0
                    key = (r["city"].strip().lower(), r["state"].strip().upper())
                    if key not in places:
                        places[key] = (lat, lon, pop_p)
                        if pop_p > 0:
                            place_pops.append((lat, lon, pop_p, r["city"], r["state"]))
                except ValueError:
                    pass
    place_pop_idx = GridIndex(place_pops)

    uap23 = []
    structured_shapes = {"triangle", "disk", "cigar", "cylinder", "chevron", "diamond", "oval", "rectangle"}
    light_shapes = {"light", "circle", "fireball", "sphere", "flash", "star"}
    with open(os.path.join(DATA, "ufo_sightings_2023.csv"), encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r["country_code"] != "US" or r["state"] not in CONTIG_STATES:
                continue
            key = (r["city"].strip().lower(), r["state"].strip().upper())
            coord = places.get(key)
            if not coord:
                continue
            lat, lon, _ = coord
            yr_str = r["reported_date_time_utc"][:4]
            yr = int(yr_str) if yr_str.isdigit() else 0
            shp = (r["shape"] or "").strip().lower()
            uap23.append((lat, lon, yr, shp))
            _, hit = county_idx.nearest(lat, lon)
            if hit is not None:
                c = counties[hit[2]]
                c["uap_2023"] += 1
                if 1990 <= yr <= 2018:
                    c["uap_pre_starlink"] += 1
                elif yr >= 2019:
                    c["uap_post_starlink"] += 1
                if shp in structured_shapes:
                    c["uap_structured"] += 1
                elif shp in light_shapes:
                    c["uap_lights"] += 1

    uap19 = []
    with open(os.path.join(DATA, "ufo_sightings_2019.csv"), encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            st = (r["state"] or "").strip().upper()
            if (r["country"] or "").strip().lower() != "us" or st not in CONTIG_STATES:
                continue
            try:
                lat, lon = float(r["latitude"]), float(r["longitude"])
            except ValueError:
                continue
            if not (24.0 <= lat <= 50.0 and -126.0 <= lon <= -66.0):
                continue
            uap19.append((lat, lon))
            _, hit = county_idx.nearest(lat, lon)
            if hit is not None:
                counties[hit[2]]["uap_2019"] += 1

    print(f"   Matched contiguous-US reports: NUFORC-2023 = {len(uap23):,} | NUFORC-2019 = {len(uap19):,}")
    uap23_idx = GridIndex(uap23)
    uap19_idx = GridIndex(uap19)

    print("3. Loading WRI Power Plants & OurAirports (Nuclear vs. Matched Non-Nuclear Controls)...")
    nuke_plants = []
    non_nuke_plants = []
    with open(os.path.join(DATA, "wri_power_plants.csv"), encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r["country"] != "USA":
                continue
            try:
                lat, lon = float(r["latitude"]), float(r["longitude"])
                cap = float(r["capacity_mw"])
            except ValueError:
                continue
            if not (24.5 <= lat <= 49.5 and -125.0 <= lon <= -66.5):
                continue
            fuel = r["primary_fuel"]
            if fuel == "Nuclear":
                nuke_plants.append({"name": r["name"], "lat": lat, "lon": lon, "cap_mw": cap, "fuel": fuel})
            elif fuel in ("Coal", "Gas", "Hydro", "Oil") and cap >= 500.0:
                non_nuke_plants.append({"name": r["name"], "lat": lat, "lon": lon, "cap_mw": cap, "fuel": fuel})

    airports_all = []
    mil_airbases = []
    with open(os.path.join(DATA, "ourairports.csv"), encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f):
            if r["iso_country"] != "US":
                continue
            st = (r["iso_region"] or "").replace("US-", "")
            if st not in CONTIG_STATES:
                continue
            tp = r["type"]
            if tp not in ("large_airport", "medium_airport", "small_airport"):
                continue
            try:
                lat, lon = float(r["latitude_deg"]), float(r["longitude_deg"])
            except ValueError:
                continue
            nm = r["name"]
            if tp in ("large_airport", "medium_airport"):
                airports_all.append((lat, lon, tp, nm))
            if tp in ("large_airport", "medium_airport") and NON_NUCLEAR_MIL_RE.search(nm):
                mil_airbases.append({"name": nm, "state": st, "lat": lat, "lon": lon, "type": tp})

    airport_idx = GridIndex(airports_all)
    # Keep only non-nuclear controls >= 60 km from any nuclear plant or nuclear weapons site
    all_nuke_coords = [(p["lat"], p["lon"]) for p in nuke_plants] + [(s[2], s[3]) for s in NUCLEAR_WEAPONS_SITES]
    def min_dist_to_nuke(lat, lon):
        return min(haversine_km(lat, lon, nl, nlo) for nl, nlo in all_nuke_coords)

    clean_non_nuke_plants = [p for p in non_nuke_plants if min_dist_to_nuke(p["lat"], p["lon"]) >= 60.0]
    clean_non_nuke_mil = [m for m in mil_airbases if min_dist_to_nuke(m["lat"], m["lon"]) >= 60.0]
    print(f"   Nuclear plants={len(nuke_plants)} | Control >=500MW plants={len(clean_non_nuke_plants)}")
    print(f"   Nuclear weapons/DOE sites={len(NUCLEAR_WEAPONS_SITES)} | Control non-nuke mil airbases={len(clean_non_nuke_mil)}")

    def site_metrics(lat, lon, radius_km=30.0):
        # Exact city-level population within radius_km from places_2023 (eliminates county-centroid mismatch, e.g. Seattle vs Kitsap!)
        near_p = place_pop_idx.within_km(lat, lon, radius_km)
        pop_city = sum(it[2] for _, it in near_p)
        # Fallback for remote desert/silo sites with sparse incorporated places: county density * area
        _, hit = county_idx.nearest(lat, lon)
        c0 = counties[hit[2]]
        pop_dens_est = (c0["pop"] / c0["area_km2"]) * (math.pi * radius_km * radius_km)
        pop = max(pop_city, min(pop_dens_est, 50000.0), 1000.0)
        n23 = len(uap23_idx.within_km(lat, lon, radius_km))
        n19 = len(uap19_idx.within_km(lat, lon, radius_km))
        n_ap = len(airport_idx.within_km(lat, lon, 50.0))
        area = math.pi * radius_km * radius_km
        return {
            "pop_r": round(pop),
            "n23": n23, "n19": n19, "n_airports_50km": n_ap,
            "density23_per_1000km2": n23 / (area / 1000.0),
            "rate23_per_100k": (n23 / max(1.0, pop)) * 100000.0,
            "rate19_per_100k": (n19 / max(1.0, pop)) * 100000.0,
        }

    # Precompute metrics at R = 30 km and R = 50 km
    us_dens23 = len(uap23) / (tot_us_area / 1000.0)
    us_rate23 = (len(uap23) / tot_us_pop) * 100000.0
    us_rate19 = (len(uap19) / tot_us_pop) * 100000.0

    print("4. Running Test 1-3: Naive Density, Pop-Normalized Rates & 1-to-1 Matched Facility Pairs...")
    for p in nuke_plants:
        p["m30"] = site_metrics(p["lat"], p["lon"], 30.0)
        p["m50"] = site_metrics(p["lat"], p["lon"], 50.0)
    for p in clean_non_nuke_plants:
        p["m30"] = site_metrics(p["lat"], p["lon"], 30.0)
        p["m50"] = site_metrics(p["lat"], p["lon"], 50.0)

    nuke_weap_objs = [{"name": s[0], "state": s[1], "lat": s[2], "lon": s[3], "cat": s[4],
                       "m30": site_metrics(s[2], s[3], 30.0), "m50": site_metrics(s[2], s[3], 50.0)}
                      for s in NUCLEAR_WEAPONS_SITES]
    for m in clean_non_nuke_mil:
        m["m30"] = site_metrics(m["lat"], m["lon"], 30.0)
        m["m50"] = site_metrics(m["lat"], m["lon"], 50.0)

    def match_1to1(treated, controls, rkey="m30"):
        used = set()
        pairs = []
        for t in treated:
            t_lpop = math.log(max(100.0, t[rkey]["pop_r"]))
            best_i = None
            best_cost = 1e18
            for i, c in enumerate(controls):
                if i in used:
                    continue
                c_lpop = math.log(max(100.0, c[rkey]["pop_r"]))
                # Match strictly on log(pop), latitude, longitude (regional climate/reporting baseline), and airport density
                dist_deg = math.hypot(t["lat"] - c["lat"], (t["lon"] - c["lon"]) * 0.75)
                cost = 3.0 * abs(t_lpop - c_lpop) + 0.08 * dist_deg + 0.10 * abs(t[rkey]["n_airports_50km"] - c[rkey]["n_airports_50km"])
                if cost < best_cost:
                    best_cost = cost
                    best_i = i
            if best_i is not None:
                used.add(best_i)
                pairs.append((t, controls[best_i]))
        return pairs

    plant_pairs_30 = match_1to1(nuke_plants, clean_non_nuke_plants, "m30")
    plant_pairs_50 = match_1to1(nuke_plants, clean_non_nuke_plants, "m50")
    mil_pairs_50 = match_1to1(nuke_weap_objs, clean_non_nuke_mil, "m50")
    mil_pairs_30 = match_1to1(nuke_weap_objs, clean_non_nuke_mil, "m30")

    def summarize_pairs(pairs, rkey):
        t_pop = [t[rkey]["pop_r"] for t, _ in pairs]
        c_pop = [c[rkey]["pop_r"] for _, c in pairs]
        t_r23 = [t[rkey]["rate23_per_100k"] for t, _ in pairs]
        c_r23 = [c[rkey]["rate23_per_100k"] for _, c in pairs]
        t_r19 = [t[rkey]["rate19_per_100k"] for t, _ in pairs]
        c_r19 = [c[rkey]["rate19_per_100k"] for _, c in pairs]
        t_d23 = [t[rkey]["density23_per_1000km2"] for t, _ in pairs]
        c_d23 = [c[rkey]["density23_per_1000km2"] for _, c in pairs]
        return {
            "balance_median_pop": {"treated": round(statistics.median(t_pop)), "control": round(statistics.median(c_pop))},
            "naive_density_vs_us": {
                "treated_mean_per_1000km2": round(sum(t_d23) / len(t_d23), 2),
                "us_land_mean_per_1000km2": round(us_dens23, 2),
                "naive_fold_vs_us": round((sum(t_d23) / len(t_d23)) / us_dens23, 3),
                "control_mean_per_1000km2": round(sum(c_d23) / len(c_d23), 2),
            },
            "nuforc_2023_rate_per_100k": paired_perm_test(t_r23, c_r23),
            "nuforc_2019_rate_per_100k": paired_perm_test(t_r19, c_r19),
        }

    # Distance-decay rings (0-15, 15-30, 30-50, 50-100 km) for Nuclear Plants vs Matched Non-Nuclear Plants
    rings = [(0, 15), (15, 30), (30, 50), (50, 100)]
    ring_curves = {}
    for label, pair_set in [("nuclear_power_plants", plant_pairs_50), ("nuclear_weapons_sites", mil_pairs_50)]:
        ring_out = []
        for r0, r1 in rings:
            tr_rates, cr_rates = [], []
            for t, c in pair_set:
                for obj, acc in ((t, tr_rates), (c, cr_rates)):
                    # sightings & exact city-level population in annulus [r0, r1]
                    s_in = [1 for d, _ in uap23_idx.within_km(obj["lat"], obj["lon"], r1) if d >= r0]
                    p_in = [it[2] for d, it in place_pop_idx.within_km(obj["lat"], obj["lon"], r1) if d >= r0]
                    pop_ring = sum(p_in)
                    if pop_ring < 2000:
                        _, hit = county_idx.nearest(obj["lat"], obj["lon"])
                        c0 = counties[hit[2]]
                        pop_ring = max(2000.0, (c0["pop"] / c0["area_km2"]) * math.pi * (r1 * r1 - r0 * r0))
                    acc.append(len(s_in) / pop_ring * 100000.0)
            ring_out.append({
                "ring_km": f"{r0}-{r1}",
                "treated_mean_per_100k": round(sum(tr_rates) / len(tr_rates), 3),
                "control_mean_per_100k": round(sum(cr_rates) / len(cr_rates), 3),
                "ratio": round((sum(tr_rates) / len(tr_rates)) / max(1e-9, sum(cr_rates) / len(cr_rates)), 4),
            })
        ring_curves[label] = ring_out

    print("5. Running Test 4: Full Contiguous-US County-Level Regressions (N ~ 3,108 counties)...")
    nuke_plant_idx = GridIndex([(p["lat"], p["lon"]) for p in nuke_plants])
    nuke_weap_idx = GridIndex([(s[2], s[3]) for s in NUCLEAR_WEAPONS_SITES])
    non_nuke_plant_idx = GridIndex([(p["lat"], p["lon"]) for p in clean_non_nuke_plants])
    non_nuke_mil_idx = GridIndex([(m["lat"], m["lon"]) for m in clean_non_nuke_mil])

    states_sorted = sorted(CONTIG_STATES)
    state_to_col = {s: idx for idx, s in enumerate(states_sorted[1:])}  # AL = reference

    X_base = []
    X_fe = []
    y23 = []
    y19 = []
    y_pre = []
    y_post = []
    y_struct = []
    y_lights = []
    y_lograte = []

    base_names = [
        "intercept", "log_pop", "log_area", "log_airports_50km",
        "lat_std", "lon_std",
        "nuke_plant_30km", "nuke_weapons_50km",
        "ctrl_power_plant_30km", "ctrl_mil_base_50km",
    ]
    fe_names = base_names + [f"st_{s}" for s in states_sorted[1:]]

    n_c_nplant = 0
    n_c_nweap = 0
    for c in counties:
        has_np = 1.0 if len(nuke_plant_idx.within_km(c["lat"], c["lon"], 30.0)) > 0 else 0.0
        has_nw = 1.0 if len(nuke_weap_idx.within_km(c["lat"], c["lon"], 50.0)) > 0 else 0.0
        has_cp = 1.0 if len(non_nuke_plant_idx.within_km(c["lat"], c["lon"], 30.0)) > 0 else 0.0
        has_cm = 1.0 if len(non_nuke_mil_idx.within_km(c["lat"], c["lon"], 50.0)) > 0 else 0.0
        n_ap = len(airport_idx.within_km(c["lat"], c["lon"], 50.0))
        if has_np:
            n_c_nplant += 1
        if has_nw:
            n_c_nweap += 1
        row_b = [
            1.0,
            math.log(c["pop"]),
            math.log(c["area_km2"]),
            math.log(1.0 + n_ap),
            (c["lat"] - 38.0) / 5.0,
            (c["lon"] + 92.0) / 15.0,
            has_np, has_nw, has_cp, has_cm,
        ]
        st_vec = [0.0] * (len(states_sorted) - 1)
        if c["state"] in state_to_col:
            st_vec[state_to_col[c["state"]]] = 1.0
        X_base.append(row_b)
        X_fe.append(row_b + st_vec)
        y23.append(c["uap_2023"])
        y19.append(c["uap_2019"])
        y_pre.append(c["uap_pre_starlink"])
        y_post.append(c["uap_post_starlink"])
        y_struct.append(c["uap_structured"])
        y_lights.append(c["uap_lights"])
        y_lograte.append(math.log((c["uap_2023"] + 0.5) / (c["pop"] / 100000.0)))

    glm_2023_base = fit_poisson_quasi(X_base, y23, base_names)
    glm_2023_fe = fit_poisson_quasi(X_fe, y23, fe_names)
    glm_2019_fe = fit_poisson_quasi(X_fe, y19, fe_names)
    glm_pre_starlink = fit_poisson_quasi(X_fe, y_pre, fe_names)
    glm_post_starlink = fit_poisson_quasi(X_fe, y_post, fe_names)
    glm_structured = fit_poisson_quasi(X_fe, y_struct, fe_names)
    glm_lights = fit_poisson_quasi(X_fe, y_lights, fe_names)
    ols_lograte_fe = fit_ols_hc1(X_fe, y_lograte, fe_names)

    # Leave-one-site-out check on nuclear weapons sites in county Quasi-Poisson GLM (checks metro dominance!)
    loso = []
    for drop_i, site in enumerate(NUCLEAR_WEAPONS_SITES):
        sub_idx = GridIndex([(s[2], s[3]) for k, s in enumerate(NUCLEAR_WEAPONS_SITES) if k != drop_i])
        X_sub = []
        for idx_c, c in enumerate(counties):
            row = X_fe[idx_c][:]
            row[7] = 1.0 if len(sub_idx.within_km(c["lat"], c["lon"], 50.0)) > 0 else 0.0
            X_sub.append(row)
        g_sub = fit_poisson_quasi(X_sub, y23, fe_names)
        nw_s = g_sub["coefs"]["nuke_weapons_50km"]
        loso.append({"dropped": site[0], "irr": nw_s["irr"], "p": nw_s["p_two_sided"]})
    loso.sort(key=lambda x: x["irr"])

    def slim_glm(res):
        return {
            "n": res["n"],
            "dispersion_phi": res.get("dispersion_phi"),
            "r2": res.get("r2"),
            "key_coefs": {k: res["coefs"][k] for k in base_names[1:]},
        }

    # Per-site table for the 18 nuclear weapons / DOE sites (great for transparency!)
    weap_table = []
    for t, c in mil_pairs_50:
        weap_table.append({
            "site": t["name"], "state": t["state"], "category": t["cat"],
            "pop_50km": t["m50"]["pop_r"], "uap23_50km": t["m50"]["n23"],
            "rate23_per_100k": round(t["m50"]["rate23_per_100k"], 2),
            "matched_ctrl": c["name"], "ctrl_state": c["state"],
            "ctrl_pop_50km": c["m50"]["pop_r"], "ctrl_uap23_50km": c["m50"]["n23"],
            "ctrl_rate23_per_100k": round(c["m50"]["rate23_per_100k"], 2),
        })

    results = {
        "meta": {
            "n_counties": len(counties),
            "us_contig_pop_2023": tot_us_pop,
            "us_contig_land_km2": round(tot_us_area, 1),
            "n_nuforc_2023_us": len(uap23),
            "n_nuforc_2019_us": len(uap19),
            "us_baseline_dens23_per_1000km2": round(us_dens23, 3),
            "us_baseline_rate23_per_100k": round(us_rate23, 3),
            "us_baseline_rate19_per_100k": round(us_rate19, 3),
            "n_nuclear_power_plants": len(nuke_plants),
            "n_control_power_plants": len(clean_non_nuke_plants),
            "n_nuclear_weapons_sites": len(NUCLEAR_WEAPONS_SITES),
            "n_control_mil_airbases": len(clean_non_nuke_mil),
            "counties_within_30km_nuke_plant": n_c_nplant,
            "counties_within_50km_nuke_weapons": n_c_nweap,
        },
        "matched_pairs": {
            "nuclear_power_plants_30km": summarize_pairs(plant_pairs_30, "m30"),
            "nuclear_power_plants_50km": summarize_pairs(plant_pairs_50, "m50"),
            "nuclear_weapons_sites_30km": summarize_pairs(mil_pairs_30, "m30"),
            "nuclear_weapons_sites_50km": summarize_pairs(mil_pairs_50, "m50"),
        },
        "distance_decay_rings": ring_curves,
        "county_regressions": {
            "quasi_poisson_2023_no_fe": slim_glm(glm_2023_base),
            "quasi_poisson_2023_state_fe": slim_glm(glm_2023_fe),
            "quasi_poisson_2019_state_fe": slim_glm(glm_2019_fe),
            "quasi_poisson_pre_starlink_1990_2018": slim_glm(glm_pre_starlink),
            "quasi_poisson_post_starlink_2019_2023": slim_glm(glm_post_starlink),
            "quasi_poisson_structured_shapes": slim_glm(glm_structured),
            "quasi_poisson_lights_fireballs": slim_glm(glm_lights),
            "ols_hc1_lograte_state_fe": slim_glm(ols_lograte_fe),
        },
        "nuclear_weapons_site_table": weap_table,
        "leave_one_weapons_site_out_glm": loso,
    }

    out_path = os.path.join(RES, "uap_nuclear_audit.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print("\n================ STUDY 4 HEADLINE SUMMARY ================")
    for k, v in results["matched_pairs"].items():
        nd = v["naive_density_vs_us"]
        r23 = v["nuforc_2023_rate_per_100k"]
        r19 = v["nuforc_2019_rate_per_100k"]
        print(f"  {k:28s}: naive={nd['naive_fold_vs_us']:.2f}x US | 2023 matched RR={r23['rate_ratio_means']:.3f} (med {r23['rate_ratio_medians']:.3f}, p_exc={r23['p_perm_excess_one_sided']:.4f}) | 2019 RR={r19['rate_ratio_means']:.3f} (p={r19['p_perm_excess_one_sided']:.4f})")
    print("\n  County Quasi-Poisson GLM (State FE, N=3,108):")
    for mname in ["quasi_poisson_2023_state_fe", "quasi_poisson_2019_state_fe", "quasi_poisson_pre_starlink_1990_2018", "quasi_poisson_post_starlink_2019_2023", "quasi_poisson_structured_shapes", "ols_hc1_lograte_state_fe"]:
        kc = results["county_regressions"][mname]["key_coefs"]
        np_c = kc["nuke_plant_30km"]
        nw_c = kc["nuke_weapons_50km"]
        cp_c = kc["ctrl_power_plant_30km"]
        cm_c = kc["ctrl_mil_base_50km"]
        k_irr = "irr" if "irr" in np_c else "irr_exp_beta"
        print(f"    {mname:38s}: NukePlant IRR={np_c[k_irr]:.3f} (p={np_c['p_two_sided']:.4f}) | NukeWeap IRR={nw_c[k_irr]:.3f} (p={nw_c['p_two_sided']:.4f}) | CtrlPlant={cp_c[k_irr]:.3f} | CtrlMil={cm_c[k_irr]:.3f}")
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
