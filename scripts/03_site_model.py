"""Multi-criteria (AHP) selection of water-conservation sites for tiger, elephant and both species.

Settlement rule: distance from mapped settlements (GHSL / WorldCover / forest-map built-up patches plus
OpenStreetMap village and hamlet points). Scenarios 1-5 km; 2 km is the base case.
"Both" sites must pass both species' rules and are ranked by the geometric mean of the two scores.
Priority 1 (100 sites) is shared among landscape units (each protected area, and each district's forest
outside protected areas) in proportion to their candidate sites, so that one large block cannot take every slot.
"""
import json
import warnings
from pathlib import Path

import geopandas as gpd
import numba as nb
import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
L = ROOT / "outputs" / "02_layers"
V = ROOT / "outputs" / "02_vectors"
OUT = ROOT / "outputs" / "03_results"
OUT.mkdir(parents=True, exist_ok=True)
CELL, SPACING_M, TOP_N, BASE_KM = 40.0, 2000, 100, 2
SCENARIOS = (1, 2, 3, 4, 5)
SPECIES = ("tiger", "elephant", "both")
LIM = dict(slope=11.3, catch_min=5, catch_max=1000, soil=40, mine=1000, major=300, minor=100, water=60,
           tiger_forest5=0.4, elephant_forest3=0.3)
FT_NAMES = {1: "Semi-evergreen", 2: "High-level Sal", 3: "Moist low-level Sal", 4: "Valley Sal", 5: "Dry Sal",
            6: "Moist mixed deciduous", 7: "Dry mixed deciduous", 8: "Bamboo brakes", 9: "Dry deciduous scrub",
            10: "Trees outside forest", 11: "Grassland", 12: "Agriculture", 13: "Built-up", 14: "Barren", 15: "Water", 16: "Wetland"}
PROT_NAMES = {0: "Outside protected area", 2: "Sanctuary / elephant reserve", 3: "Tiger reserve buffer", 4: "Tiger reserve core"}


def r(n):
    with rasterio.open(L / f"{n}.tif") as s:
        return s.read(1)


with rasterio.open(L / "aoi.tif") as s:
    PROFILE, T = s.profile.copy(), s.transform
    aoi = s.read(1) > 0
H, W = aoi.shape
IX = np.flatnonzero(aoi.ravel())  # all scoring is done on study-area cells only (saves memory)


def v(n):
    return r(n).ravel()[IX]


def save(name, vec, fill=np.nan):
    a = np.full(H * W, fill, "float32")
    a[IX] = vec
    with rasterio.open(OUT / f"{name}.tif", "w", **PROFILE) as d:
        d.write(a.reshape(H, W), 1)


def up(a, lo, hi):
    return np.clip((a - lo) / (hi - lo), 0, 1).astype("float32")


def down(a, lo, hi):
    return 1 - up(a, lo, hi)


def pct(a):
    """Percentile rank (0-1) within the study area."""
    a = np.nan_to_num(a, nan=np.nanmin(a))
    return (np.argsort(np.argsort(a, kind="stable"), kind="stable") / a.size).astype("float32")


def ahp(M):
    M = np.array(M, float)
    vals, vecs = np.linalg.eig(M)
    i = np.argmax(vals.real)
    w = np.abs(vecs[:, i].real)
    w /= w.sum()
    n = len(M)
    RI = {3: .58, 4: .90, 5: 1.12, 6: 1.24, 7: 1.32}[n]
    return w, ((vals[i].real - n) / (n - 1)) / RI


# ------------------------------------------------------------------ inputs (study-area vectors)
d_settle, d_water, d_crop, d_mine = v("dist_settlement_m"), v("dist_perennial_water_m"), v("dist_cropland_m"), v("dist_mine_m")
d_any, d_major, d_minor = v("dist_road_any_m"), v("dist_road_major_m"), v("dist_road_minor_m")
slope, upa = v("slope_deg"), v("upstream_area_ha")
cat_a, cat_q = v("catchment_soil_loss_tha"), v("catchment_runoff_mm")
ftype, dens, prot = v("forest_type").astype(int), v("forest_density_class").astype(int), np.nan_to_num(v("protection")).astype(int)
f3, f5 = v("forest_frac_3km"), v("forest_frac_5km")
hsi = {"tiger": v("hsi_tiger"), "elephant": v("hsi_elephant")}
canopy = np.nan_to_num(v("canopy_pct"))
FT_ELEPHANT = np.array([0, .7, .7, .9, 1., .75, 1., .8, 1., .4, .2, .6, .15, 0, .05, .3, .6], "float32")
PROT = {"tiger": np.array([.2, .2, .6, .75, 1.], "float32"), "elephant": np.array([.4, .4, 1., .9, .9], "float32")}

water_criteria = {
    "Catchment runoff": lambda: pct(cat_q),
    "Catchment size": lambda: (up(upa, 5, 25) * down(upa, 200, 1000) * .7 + .3 * up(upa, 5, 25)).astype("float32"),
    "Soil water retention (clay)": lambda: up(v("soil_clay_pct"), 20, 40),
    "Topographic wetness": lambda: pct(v("twi")),
    "Rainfall": lambda: up(v("rain_annual_mm"), *np.nanpercentile(v("rain_annual_mm"), [1, 99])),
}
terrain_criteria = {
    "Catchment soil loss": lambda: down(cat_a, 5, LIM["soil"]),
    "Slope": lambda: down(slope, 3, LIM["slope"]),
    "Local soil loss": lambda: down(v("rusle_A_tha"), 5, LIM["soil"]),
}
MAT_WATER = [[1, 2, 3, 4, 5], [1/2, 1, 2, 3, 4], [1/3, 1/2, 1, 2, 3], [1/4, 1/3, 1/2, 1, 2], [1/5, 1/4, 1/3, 1/2, 1]]
MAT_TERRAIN = [[1, 2, 3], [1/2, 1, 2], [1/3, 1/2, 1]]
MAT_DIST5 = [[1, 2, 3, 3, 4], [1/2, 1, 2, 2, 3], [1/3, 1/2, 1, 1, 2], [1/3, 1/2, 1, 1, 2], [1/4, 1/3, 1/2, 1/2, 1]]
MODELS = {
    "tiger": {
        "groups": {
            "Water availability": (water_criteria, MAT_WATER),
            "Tiger need and use": ({
                "Tiger habitat suitability": lambda: hsi["tiger"],
                "Water gap": lambda: up(d_water, 500, 2500),
                "Prey forage (dry-season NDVI)": lambda: pct(v("ndvi_dry_aprmay")),
                "Canopy shade": lambda: up(canopy, 10, 70),
            }, [[1, 1, 2, 3], [1, 1, 2, 3], [1/2, 1/2, 1, 2], [1/3, 1/3, 1/2, 1]]),
            "Terrain and erosion": (terrain_criteria, MAT_TERRAIN),
            "Human disturbance": ({
                "Settlement distance": lambda: up(d_settle, 1000, 5000),
                "Road distance": lambda: up(d_any, 200, 2000),
                "Protection status": lambda: PROT["tiger"][prot],
                "Cropland distance": lambda: up(d_crop, 200, 1500),
                "Mine distance": lambda: up(d_mine, 1000, 5000),
            }, MAT_DIST5),
        },
        # tigers are more sensitive to people than elephants, so disturbance weighs as much as water and need
        "group_matrix": [[1, 1, 2, 1], [1, 1, 2, 1], [1/2, 1/2, 1, 1/2], [1, 1, 2, 1]],
    },
    "elephant": {
        "groups": {
            "Water availability": (water_criteria, MAT_WATER),
            "Elephant need and use": ({
                "Elephant habitat suitability": lambda: hsi["elephant"],
                "Water gap": lambda: up(d_water, 1000, 4000),
                "Forest type preference": lambda: FT_ELEPHANT[np.clip(ftype, 0, 16)],
                "Dry-season forage (NDVI)": lambda: pct(v("ndvi_dry_aprmay")),
                "Forest connectivity (3 km)": lambda: up(f3, .1, .7),
            }, [[1, 1, 2, 2, 3], [1, 1, 2, 2, 3], [1/2, 1/2, 1, 1, 2], [1/2, 1/2, 1, 1, 2], [1/3, 1/3, 1/2, 1/2, 1]]),
            "Terrain and erosion": (terrain_criteria, MAT_TERRAIN),
            "Human disturbance": ({
                "Cropland distance": lambda: up(d_crop, 500, 3000),
                "Settlement distance": lambda: up(d_settle, 1000, 4000),
                "Protection status": lambda: PROT["elephant"][prot],
                "Road distance": lambda: up(d_any, 100, 1500),
                "Mine distance": lambda: up(d_mine, 1000, 5000),
            }, MAT_DIST5),
        },
        "group_matrix": [[1, 1, 2, 2], [1, 1, 2, 2], [.5, .5, 1, 1], [.5, .5, 1, 1]],  # as in Lemru
    },
}

# ------------------------------------------------------------------ AHP scores
scores, weights_all, cr, crit_fns = {}, [], {}, {}
perennial = v("water_perennial") > 0
for sp, m in MODELS.items():
    gw, gcr = ahp(m["group_matrix"])
    cr[sp] = {"groups": float(gcr)}
    sc = np.zeros(IX.size, "float32")
    crit_fns[sp] = []
    for (g, (crit, mat)), gv in zip(m["groups"].items(), gw):
        w, c = ahp(mat)
        cr[sp][g] = float(c)
        for (k, fn), x in zip(crit.items(), w):
            weights_all.append({"species": sp, "group": g, "criterion": k, "group_weight": gv,
                                "within_group_weight": x, "final_weight": gv * x})
            sc += fn() * float(gv * x)
            crit_fns[sp].append((k, fn, float(gv * x)))
    scores[sp] = sc * 100
    save(f"suitability_{sp}", np.where(perennial, np.nan, scores[sp]))
    print(sp, "score done", flush=True)
scores["both"] = np.sqrt(scores["tiger"] * scores["elephant"])
save("suitability_both", np.where(perennial, np.nan, scores["both"]))
weights = pd.DataFrame(weights_all)
weights.to_csv(OUT / "ahp_weights.csv", index=False)

# ------------------------------------------------------------------ eligibility
water_near = ndi.distance_transform_edt(~(r("water_any") > 0), sampling=CELL).ravel()[IX] < LIM["water"]
common = {
    "Slope <= 11.3 deg": slope <= LIM["slope"],
    "Not on or next to existing water": ~water_near,
    "Natural vegetation (forest, scrub, grassland)": np.isin(ftype, [1, 2, 3, 4, 5, 6, 7, 8, 9, 11]) & np.isin(dens, [1, 2, 3, 4]),
    "Mine >= 1 km": d_mine >= LIM["mine"],
    "Roads clear (major >= 300 m, minor >= 100 m)": (d_major >= LIM["major"]) & (d_minor >= LIM["minor"]),
    "Catchment soil loss <= 40 t/ha/yr": cat_a <= LIM["soil"],
}
extra = {
    "tiger": {"Forest canopy >= 10 %": np.isin(dens, [1, 2, 3]), "Forest block: >= 40 % forest within 5 km": f5 >= LIM["tiger_forest5"]},
    "elephant": {"Forest block: >= 30 % forest within 3 km": f3 >= LIM["elephant_forest3"]},
}
extra["both"] = {**extra["tiger"], **extra["elephant"]}
drain = (upa >= LIM["catch_min"]) & (upa <= LIM["catch_max"])
land, funnels = {}, []
for sp in SPECIES:
    m = np.ones(IX.size, bool)
    funnels.append({"species": sp, "step": "Study area", "area_km2": IX.size * CELL ** 2 / 1e6})
    for k, c in {**common, **extra[sp]}.items():
        m &= c
        funnels.append({"species": sp, "step": k, "area_km2": m.sum() * CELL ** 2 / 1e6})
    land[sp] = m


@nb.njit(cache=True)
def greedy(idx, h, w, rad):
    blocked = np.zeros((h, w), np.bool_)
    out = []
    r2 = rad * rad
    for i in idx:
        y, x = i // w, i % w
        if blocked[y, x]:
            continue
        out.append(i)
        for yy in range(max(0, y - rad), min(h, y + rad + 1)):
            for xx in range(max(0, x - rad), min(w, x + rad + 1)):
                if (yy - y) ** 2 + (xx - x) ** 2 <= r2:
                    blocked[yy, xx] = True
    return np.array(out, dtype=np.int64)


def pick(mask, s):
    c = np.flatnonzero(mask)
    o = c[np.argsort(-s[c], kind="stable")]
    sel = greedy(IX[o], H, W, int(SPACING_M / CELL))  # flat grid indices
    return np.searchsorted(IX, sel)  # back to study-area vector positions


# ------------------------------------------------------------------ site tables
dists = gpd.read_file(V / "districts.gpkg").set_index("district_id").district
pas = gpd.read_file(V / "protected_areas.gpkg").set_index("pa_id")
places = gpd.read_file(V / "osm_places.gpkg")
places = places[places.name.fillna("") != ""]
vt = cKDTree(np.c_[places.geometry.x, places.geometry.y])
did, pid = v("district_id").astype(int), v("pa_id").astype(int)
X = {k: v(k) for k in ("dem_m", "rain_annual_mm", "rusle_A_tha", "catchment_soil_loss_tableC_tha", "stream_order", "soil_clay_pct")}


def structure(a, sl, order):
    if a < 25:
        return "Water hole / saucer pond"
    if a <= 200 and sl <= 5:
        return "Percolation tank / earthen pond"
    return "Check dam / stop dam" if order >= 2 else "Percolation tank / earthen pond"


def table(pos, sp, km):
    g = IX[pos]
    y, x = np.divmod(g, W)
    px, py = rasterio.transform.xy(T, y, x)
    px, py = np.array(px), np.array(py)
    dnear, near = vt.query(np.c_[px, py])
    d = gpd.GeoDataFrame({
        "species": sp, "scenario_km": km, "score": scores[sp][pos].round(2),
        "score_tiger": scores["tiger"][pos].round(2), "score_elephant": scores["elephant"][pos].round(2),
        "district": [dists.get(i, "") for i in did[pos]],
        "protected_area": [pas.NP_NAME.get(i, "") if i else "" for i in pid[pos]],
        "protection": [PROT_NAMES[int(i)] for i in prot[pos]],
        "structure": [structure(a, s, o) for a, s, o in zip(upa[pos], slope[pos], X["stream_order"][pos])],
        "forest_type": [FT_NAMES.get(int(i), "") for i in ftype[pos]], "canopy_pct": canopy[pos].round(0),
        "hsi_tiger": hsi["tiger"][pos].round(2), "hsi_elephant": hsi["elephant"][pos].round(2),
        "elev_m": X["dem_m"][pos].round(0), "slope_deg": slope[pos].round(1),
        "catchment_ha": upa[pos].round(1), "runoff_mm": cat_q[pos].round(0),
        "yield_m3_yr": (upa[pos] * 10 * cat_q[pos]).round(-1),
        "catch_soil_loss_tha": cat_a[pos].round(1), "catch_soil_loss_tableC": X["catchment_soil_loss_tableC_tha"][pos].round(1),
        "rain_mm": X["rain_annual_mm"][pos].round(0), "clay_pct": X["soil_clay_pct"][pos].round(0),
        "settlement_km": (d_settle[pos] / 1000).round(2), "nearest_village": places.name.values[near],
        "nearest_village_km": (dnear / 1000).round(2),
        "water_km": (d_water[pos] / 1000).round(2), "road_km": (d_any[pos] / 1000).round(2),
        "crop_km": (d_crop[pos] / 1000).round(2), "mine_km": (d_mine[pos] / 1000).round(2),
    }, geometry=gpd.points_from_xy(px, py), crs=PROFILE["crs"])
    ll = d.to_crs(4326)
    d.insert(1, "lat", ll.geometry.y.round(6))
    d.insert(2, "lon", ll.geometry.x.round(6))
    d = d.sort_values("score", ascending=False).reset_index(drop=True)
    d.insert(0, "rank", np.arange(1, len(d) + 1))
    return d


def quotas(units, n_total, minimum=2):
    """Share n_total Priority-1 slots among landscape units in proportion to their candidate sites
    (largest-remainder rounding), with at least `minimum` per unit, never more than the unit has."""
    n = units.value_counts()
    q = np.minimum(n, minimum).astype(float)
    left = n_total - q.sum()
    if left > 0:
        raw = (n - q) / (n - q).sum() * left
        q += np.floor(raw)
        rem = int(round(n_total - q.sum()))
        q[(raw - np.floor(raw)).sort_values(ascending=False).index[:rem]] += 1
    return np.minimum(q, n).astype(int)


def allocate(t):
    """Landscape unit = protected area, or the district's forest outside protected areas."""
    t["unit"] = np.where(t.protected_area != "", t.protected_area, "Outside PAs: " + t.district)
    t["unit_rank"] = t.groupby("unit").score.rank(ascending=False, method="first").astype(int)
    q1 = quotas(t.unit, TOP_N)
    q2 = quotas(t.unit, 2 * TOP_N)
    t["priority"] = np.select([t.unit_rank <= t.unit.map(q1), t.unit_rank <= t.unit.map(q2)], ["Priority 1", "Priority 2"], "Reserve list")
    return t, q1


summary, base_pos, base_tab = [], {}, {}
for sp in SPECIES:
    for km in SCENARIOS:
        allowed = land[sp] & (d_settle >= km * 1000)
        cand = allowed & drain
        pos = pick(cand, scores[sp])
        t = allocate(table(pos, sp, km))[0] if pos.size else gpd.GeoDataFrame()
        save(f"eligible_{sp}_{km}km", allowed, 0)
        if len(t):
            t.drop(columns="geometry").to_csv(OUT / f"sites_{sp}_{km}km.csv", index=False)
            t.to_file(OUT / f"sites_{sp}_{km}km.gpkg", driver="GPKG")
        if km == BASE_KM:
            base_tab[sp] = t
        summary.append({"species": sp, "buffer_km": km, "study_area_beyond_buffer_pct": (d_settle >= km * 1000).mean() * 100,
                        "eligible_land_km2": allowed.sum() * CELL ** 2 / 1e6, "eligible_drainage_km2": cand.sum() * CELL ** 2 / 1e6,
                        "sites": len(t), "districts_with_sites": t["district"].nunique() if len(t) else 0,
                        "sites_in_protected_areas": int((t.protected_area != "").sum()) if len(t) else 0,
                        "mean_score": t.score.mean() if len(t) else np.nan,
                        "priority1_mean_score": t.score[t.priority == "Priority 1"].mean() if len(t) else np.nan})
        print(sp, km, "km sites", len(t), flush=True)
summary = pd.DataFrame(summary)
summary.to_csv(OUT / "scenario_summary.csv", index=False)
for sp in SPECIES:
    m = land[sp] & (d_settle >= BASE_KM * 1000)
    funnels.append({"species": sp, "step": "Settlement distance >= 2 km", "area_km2": m.sum() * CELL ** 2 / 1e6})
    funnels.append({"species": sp, "step": "On a suitable drainage line", "area_km2": (m & drain).sum() * CELL ** 2 / 1e6})
pd.DataFrame(funnels).to_csv(OUT / "constraint_funnel_2km.csv", index=False)

# ------------------------------------------------------------------ robustness and priorities, base case
rng_np = np.random.default_rng(42)
report = {"ahp_consistency_ratio": cr, "limits": LIM, "site_spacing_m": SPACING_M, "top_n": TOP_N}
for sp in SPECIES:
    b = base_tab[sp].copy()
    g = np.ravel_multi_index(rasterio.transform.rowcol(T, b.geometry.x.values, b.geometry.y.values), (H, W))
    pos = np.searchsorted(IX, g)
    limit = min(TOP_N, len(b))
    sp_list = ["tiger", "elephant"] if sp == "both" else [sp]
    mats = {}  # perturb each species' weights; for "both" both sets vary together
    for one in sp_list:
        wv = np.array([w for _, _, w in crit_fns[one]])
        Xs = np.column_stack([fn()[pos] for _, fn, _ in crit_fns[one]])
        mats[one] = Xs @ rng_np.dirichlet(wv * 60, 2000).T * 100  # sites x draws
    sim = mats[sp] if sp != "both" else np.sqrt(mats["tiger"] * mats["elephant"])
    _, q1 = allocate(b)
    stable = np.zeros(len(b))
    for u, idx in b.groupby("unit").indices.items():  # does the site stay inside its unit's Priority-1 quota?
        rk = (-sim[idx]).argsort(axis=0).argsort(axis=0)
        stable[idx] = (rk < q1[u]).mean(axis=1)
    b["priority1_stability_pct"] = (stable * 100).round(1)
    b["passes_tableC_soil_limit"] = b.catch_soil_loss_tableC <= LIM["soil"]
    b.to_file(OUT / f"sites_{sp}_2km_final.gpkg", driver="GPKG")
    b.drop(columns="geometry").to_csv(OUT / f"sites_{sp}_2km_final.csv", index=False)
    top = b[b.priority == "Priority 1"]
    pd.DataFrame({"sites": b.unit.value_counts(), "priority1": q1}).fillna(0).astype(int).sort_values("sites", ascending=False) \
        .to_csv(OUT / f"priority_allocation_{sp}.csv", index_label="landscape_unit")
    top.drop(columns="geometry").to_csv(OUT / f"priority1_{sp}_2km.csv", index=False)
    base_pos[sp] = pos
    report[sp] = {
        "base_sites": len(b), "top100_districts": top.district.value_counts().to_dict(),
        "top100_protected_areas": top.protected_area.replace("", "Outside PAs").value_counts().to_dict(),
        "top100_structures": top.structure.value_counts().to_dict(),
        "top100_score_range": [float(top.score.min()), float(top.score.max())],
        "top100_stability_median": float(top.priority1_stability_pct.median()),
        "top100_stable_ge80": int((top.priority1_stability_pct >= 80).sum()),
        "priority1_by_unit": top.unit.value_counts().to_dict(),
        "top100_pass_tableC": int(top.passes_tableC_soil_limit.sum()),
        "top100_total_yield_Mm3": float(top.yield_m3_yr.sum() / 1e6),
        "top100_min_settlement_km": float(top.settlement_km.min()),
        "all_sites_by_protected_area": b.protected_area.replace("", "Outside PAs").value_counts().to_dict(),
    }

# ------------------------------------------------------------------ water-access benefit in good habitat
full_water = r("water_perennial").ravel() > 0
for sp in ("tiger", "elephant"):
    good = hsi[sp] >= 0.6
    res = {}
    for label, pos in (("top100", base_pos[sp][base_tab[sp].priority.values == "Priority 1"]), ("all_base_sites", base_pos[sp])):
        m = full_water.copy()
        m[IX[pos]] = True
        d_after = ndi.distance_transform_edt(~m.reshape(H, W), sampling=CELL).ravel()[IX]
        if label == "top100":
            save(f"dist_water_after_top100_{sp}_m", d_after)
        res[label] = {f"{t}km": {"habitat_before_pct": float((d_water[good] <= t * 1000).mean() * 100),
                                 "habitat_after_pct": float((d_after[good] <= t * 1000).mean() * 100)} for t in (1, 2, 3)}
    report[sp]["good_habitat_km2"] = float(good.sum() * CELL ** 2 / 1e6)
    report[sp]["water_access_good_habitat"] = res
json.dump(report, open(OUT / "model_report.json", "w"), indent=1, default=str)
print(weights.round(3).to_string())
print(summary.round(2).to_string())
print(pd.DataFrame(funnels).round(1).to_string())
print(json.dumps(report, indent=1, default=str))
