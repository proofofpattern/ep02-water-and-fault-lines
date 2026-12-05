"""Proof of Pattern, Test 02: were pyramids built on water and fault lines more than chance?
Compares each site's distance to major rivers, the coast and tectonic plate boundaries
against random land points drawn from the same regions.
Data: Natural Earth 1:10m rivers (global + North America + Europe supplements) and coastline; Bird (2003) PB2002 plate boundaries.
Run: pip install numpy scipy global-land-mask && python water_test.py
"""
import csv, json
import numpy as np
from scipy.spatial import cKDTree
from global_land_mask import globe

R = 6371.0
rng = np.random.default_rng(2026)
SITES = [(r["site"], float(r["latitude"]), float(r["longitude"]), r["region"]) for r in csv.DictReader(open("sites.csv"))]
lat0 = np.array([s[1] for s in SITES]); lon0 = np.array([s[2] for s in SITES])
regions = [s[3] for s in SITES]; ureg = sorted(set(regions))


def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def line_points(path, step_km=3.0):
    """Densified points along every line in a GeoJSON file."""
    g = json.load(open(path)); pts = []
    for f in g["features"]:
        geom = f["geometry"]
        if not geom: continue
        lines = geom["coordinates"] if geom["type"] == "MultiLineString" else [geom["coordinates"]]
        for ln in lines:
            for (x1, y1), (x2, y2) in zip(ln[:-1], ln[1:]):
                a, b = xyz(y1, x1), xyz(y2, x2)
                d = R * np.arccos(np.clip(a @ b, -1, 1))
                n = max(1, int(d / step_km))
                t = np.linspace(0, 1, n + 1)[:, None]
                p = a * (1 - t) + b * t
                pts.append(p / np.linalg.norm(p, axis=1, keepdims=True))
    return np.vstack(pts)


FEATURES = {
    "rivers": ["data/ne_10m_rivers_lake_centerlines.geojson", "data/ne_10m_rivers_north_america.geojson", "data/ne_10m_rivers_europe.geojson"],
    "coast": ["data/ne_10m_coastline.geojson"],
    "faults": ["data/PB2002_boundaries.json"],
}
trees = {k: cKDTree(np.vstack([line_points(p) for p in v])) for k, v in FEATURES.items()}


def dist_km(lat, lon, key):
    d, _ = trees[key].query(xyz(np.atleast_1d(lat), np.atleast_1d(lon)))
    return 2 * R * np.arcsin(np.clip(d / 2, 0, 1))


# random land points in each region's box (sites' extent plus a 3-degree margin)
boxes = {}
for r in ureg:
    m = np.array(regions) == r
    boxes[r] = (lat0[m].min() - 3, lat0[m].max() + 3, lon0[m].min() - 3, lon0[m].max() + 3, int(m.sum()))
POOL = 20000
pool = {}
for r, (a, b, c, d, n) in boxes.items():
    la = rng.uniform(a, b, POOL * 4); lo = rng.uniform(c, d, POOL * 4)
    keep = globe.is_land(la, lo)
    pool[r] = (la[keep][:POOL], lo[keep][:POOL])

out = {"n_sites": len(SITES), "regions": {r: boxes[r][4] for r in ureg}}
ITER = 5000
for key in FEATURES:
    real = dist_km(lat0, lon0, key)
    pdist = {r: dist_km(*pool[r], key) for r in ureg}
    sims = np.empty(ITER)
    for it in range(ITER):
        sample = np.concatenate([rng.choice(pdist[r], boxes[r][4]) for r in ureg])
        sims[it] = np.median(sample)
    real_med = float(np.median(real))
    out[key] = {
        "real_median_km": real_med,
        "random_median_km_mean": float(sims.mean()),
        "random_p5": float(np.percentile(sims, 5)), "random_p95": float(np.percentile(sims, 95)),
        "p_random_as_close": float((np.sum(sims <= real_med) + 1) / (ITER + 1)),
        "real_within_10km": int((real <= 10).sum()), "real_within_50km": int((real <= 50).sum()),
        "per_site_km": {s[0]: round(float(v), 1) for s, v in zip(SITES, real)},
    }
    np.save(f"sims_{key}.npy", sims)
# Egypt dominates the count (12 of 54 sites, all on the Nile), so repeat the river test without Egypt
m = np.array(regions) != "Egypt"
real = dist_km(lat0[m], lon0[m], "rivers")
pdist = {r: dist_km(*pool[r], "rivers") for r in ureg if r != "Egypt"}
sims = np.array([np.median(np.concatenate([rng.choice(pdist[r], boxes[r][4]) for r in pdist])) for _ in range(ITER)])
out["rivers_without_egypt"] = {"real_median_km": float(np.median(real)), "random_median_km_mean": float(sims.mean()),
                               "p_random_as_close": float((np.sum(sims <= np.median(real)) + 1) / (ITER + 1))}
json.dump(out, open("results.json", "w"), indent=1)
for k in ("rivers", "coast", "faults"):
    o = out[k]; print(k, round(o["real_median_km"]), "vs", round(o["random_median_km_mean"]), "p=", round(o["p_random_as_close"], 4))
o = out["rivers_without_egypt"]; print("rivers w/o Egypt", round(o["real_median_km"]), "vs", round(o["random_median_km_mean"]), "p=", round(o["p_random_as_close"], 4))
