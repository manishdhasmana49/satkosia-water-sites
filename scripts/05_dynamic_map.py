"""Interactive web map (GitHub Pages site in docs/). Usage: 05_dynamic_map.py <leaflet.js> <leaflet.css>"""
import json
import shutil
import sys
import warnings
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import LogNorm, Normalize
from PIL import Image
from rasterio.warp import Resampling, calculate_default_transform, reproject, transform_bounds

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
L, V, R = [ROOT / "outputs" / x for x in ("02_layers", "02_vectors", "03_results")]
DOCS = ROOT / "docs"
IMG = DOCS / "img"
LIB = DOCS / "lib"
for d in (IMG, LIB):
    d.mkdir(parents=True, exist_ok=True)
shutil.copy(sys.argv[1], LIB / "leaflet.js")
shutil.copy(sys.argv[2], LIB / "leaflet.css")
(DOCS / ".nojekyll").touch()

with rasterio.open(L / "aoi.tif") as s:
    SRC_T, SRC_CRS, H, W, B = s.transform, s.crs, s.height, s.width, s.bounds
    aoi = s.read(1) > 0
DT, DW, DH = calculate_default_transform(SRC_CRS, "EPSG:3857", W, H, *B, resolution=150)
west, north = DT.c, DT.f
east, south = DT.c + DT.a * DW, DT.f + DT.e * DH
lon0, lat0, lon1, lat1 = transform_bounds("EPSG:3857", "EPSG:4326", west, south, east, north)
BOUNDS = [[lat0, lon0], [lat1, lon1]]


def warp(path, method=Resampling.nearest):
    with rasterio.open(path) as s:
        a = s.read(1).astype("float32")
    a = np.where(aoi, a, np.nan)
    o = np.full((DH, DW), np.nan, "float32")
    reproject(a, o, src_transform=SRC_T, src_crs=SRC_CRS, src_nodata=np.nan, dst_transform=DT, dst_crs="EPSG:3857",
              dst_nodata=np.nan, resampling=method)
    return o


def png(rgba, name):
    Image.fromarray((rgba * 255).astype("uint8"), "RGBA").quantize(96, method=Image.Quantize.FASTOCTREE).save(
        IMG / f"{name}.png", "PNG", optimize=True)
    return f"img/{name}.png"


def hexes(cm, n=6):
    return [matplotlib.colors.to_hex(cm(x)) for x in np.linspace(0, 1, n)]


def cont(key, path, label, unit, cmap, q=(2, 98), vmin=None, vmax=None, log=False, scale=1, group="Inputs",
         method=Resampling.average):
    a = warp(path, method) * scale
    if path.name in ("runoff_mm.tif",):
        a = np.where(warp(L / "water_perennial.tif") > 0, np.nan, a)
    f = a[np.isfinite(a)]
    lo, hi = np.percentile(f[f > 0] if log else f, q)
    lo, hi = lo if vmin is None else vmin, hi if vmax is None else vmax
    cm = plt.get_cmap(cmap)
    norm = LogNorm(max(lo, 1e-3), hi) if log else Normalize(lo, hi)
    rgba = cm(norm(np.nan_to_num(a, nan=lo)))
    rgba[..., 3] = np.isfinite(a)
    print(key, flush=True)
    return key, {"label": label, "group": group, "img": png(rgba, key), "kind": "ramp", "unit": unit,
                 "min": f"{lo:.3g}", "max": f"{hi:.3g}", "colors": hexes(cm)}


def cat(key, path, label, classes, f=None, group="Inputs"):
    a = warp(path)
    if f:
        a = f(a)
    rgba = np.zeros((*a.shape, 4))
    for val, _, c in classes:
        rgba[a == val] = matplotlib.colors.to_rgba(c)
    print(key, flush=True)
    return key, {"label": label, "group": group, "img": png(rgba, key), "kind": "classes", "classes": [[n, c] for _, n, c in classes]}


PREF = [(1, "Very low", "#edf3df"), (2, "Low", "#c5dd9e"), (3, "Moderate", "#8fbf63"), (4, "High", "#4f9345"), (5, "Very high", "#1b5e33")]
SOIL = [(1, "<5 slight", "#fff1dc"), (2, "5–10 moderate", "#fdd08e"), (3, "10–20 high", "#f8a04b"), (4, "20–40 very high", "#d9601a"), (5, ">40 severe", "#8a2f07")]
tc = lambda a: np.where(np.isfinite(a), np.digitize(a, [5, 10, 20, 40]) + 1, 0)
FT = [(1, "Semi-evergreen", "#003c30"), (2, "High-level Sal", "#00441b"), (3, "Moist low-level Sal", "#1b7837"), (4, "Valley Sal", "#01665e"),
      (5, "Dry Sal", "#5aae61"), (6, "Moist mixed deciduous", "#a6dba0"), (7, "Dry mixed deciduous", "#d9ef8b"), (8, "Bamboo brakes", "#b8a400"),
      (9, "Dry deciduous scrub", "#dfc27d"), (10, "Trees outside forest", "#bf812d"), (11, "Grassland", "#ffff99"), (12, "Agriculture", "#fbe3d0"),
      (13, "Built-up", "#d7191c"), (14, "Barren", "#bdbdbd"), (15, "Water", "#2c7fb8"), (16, "Wetland", "#7fcdbb")]
S = "Results"
layers = dict([
    cont("suit_tiger", R / "suitability_tiger.tif", "Water-site suitability: tiger", "Score 0–100", "YlGnBu", (1, 99.5), group=S),
    cont("suit_elephant", R / "suitability_elephant.tif", "Water-site suitability: elephant", "Score 0–100", "YlGnBu", (1, 99.5), group=S),
    cont("suit_both", R / "suitability_both.tif", "Water-site suitability: both species", "Score 0–100", "YlGnBu", (1, 99.5), group=S),
    cat("hsi_tiger", L / "hsi_tiger_class.tif", "Tiger habitat suitability", PREF, group="Habitat"),
    cat("hsi_elephant", L / "hsi_elephant_class.tif", "Elephant habitat suitability", PREF, group="Habitat"),
    cat("ftype", L / "forest_type.tif", "Forest type", FT, group="Habitat"),
    cat("density", L / "forest_density_class.tif", "Forest canopy density", [(1, "Very dense", "#00441b"), (2, "Moderately dense", "#238b45"),
        (3, "Open", "#74c476"), (4, "Scrub", "#d9f0a3"), (5, "Non-forest", "#f2e6c9"), (6, "Water", "#2c7fb8")], group="Habitat"),
    cat("prot", L / "protection.tif", "Protected-area zonation", [(2, "Sanctuary / elephant reserve", "#8fbf63"), (3, "Tiger reserve buffer", "#e8c37a"),
        (4, "Tiger reserve core", "#1b5e33")], group="Habitat"),
    cont("water", L / "dist_perennial_water_m.tif", "Distance to perennial water", "km", "Blues_r", vmin=0, vmax=8, scale=.001),
    cont("settle", L / "dist_settlement_m.tif", "Distance to settlements", "km", "Purples", vmin=0, vmax=5, scale=.001),
    cont("road", L / "dist_road_any_m.tif", "Distance to roads", "km", "Purples", vmin=0, vmax=5, scale=.001),
    cont("crop", L / "dist_cropland_m.tif", "Distance to cropland", "km", "Purples", vmin=0, vmax=3, scale=.001),
    cont("slope", L / "slope_deg.tif", "Slope", "Degrees", "Oranges", vmin=0, vmax=35),
    cont("elev", L / "dem_m.tif", "Elevation", "m", "YlOrBr"),
    cont("rain", L / "rain_annual_mm.tif", "Annual rainfall", "mm/yr", "Blues", (0, 100)),
    cont("runoff", L / "runoff_mm.tif", "Surface runoff", "mm/yr", "Blues", (1, 99)),
    cat("soil", L / "rusle_A_tha.tif", "RUSLE soil loss (t/ha/yr)", SOIL, tc),
    cat("catch", L / "catchment_soil_loss_tha.tif", "Catchment soil loss (t/ha/yr)", SOIL, tc),
    cont("ndvi", L / "ndvi_dry_aprmay.tif", "Dry-season NDVI (Apr–May)", "Index", "Greens", vmin=0, vmax=.8),
])
SPECIES = ("tiger", "elephant", "both")
COLS = {"tiger": "#d9480f", "elephant": "#1c6dd0", "both": "#7c3aed"}
eligible = {}
for sp in SPECIES:
    for km in range(1, 6):
        a = warp(R / f"eligible_{sp}_{km}km.tif", Resampling.mode)
        rgba = np.zeros((*a.shape, 4))
        rgba[a > 0] = matplotlib.colors.to_rgba("#39b54a")
        eligible[f"{sp}{km}"] = png(rgba, f"elig_{sp}_{km}")

FULL = ["rank", "score", "score_tiger", "score_elephant", "lat", "lon", "district", "protected_area", "protection", "structure",
        "forest_type", "canopy_pct", "hsi_tiger", "hsi_elephant", "elev_m", "slope_deg", "catchment_ha", "yield_m3_yr",
        "catch_soil_loss_tha", "settlement_km", "nearest_village", "nearest_village_km", "water_km", "road_km", "crop_km", "unit", "priority"]
sites = {}
for sp in SPECIES:
    for km in range(1, 6):
        f = R / (f"sites_{sp}_2km_final.csv" if km == 2 else f"sites_{sp}_{km}km.csv")
        d = pd.read_csv(f).fillna("")
        cols = FULL + (["priority1_stability_pct"] if km == 2 else [])
        d = d[cols]
        # compact column-oriented storage keeps the data file small
        sites[f"{sp}{km}"] = {"cols": cols, "rows": d.round(3).values.tolist()}
scen = json.loads(pd.read_csv(R / "scenario_summary.csv").round(2).to_json(orient="records"))
report = json.load(open(R / "model_report.json"))
weights = pd.read_csv(R / "ahp_weights.csv")
funnel = pd.read_csv(R / "constraint_funnel_2km.csv")
qa = json.load(open(L / "qa_preprocess.json"))


def gj(gdf, cols, tol):
    g = gdf.to_crs(4326)
    g["geometry"] = g.geometry.simplify(tol)
    out = json.loads(g[cols + ["geometry"]].to_json(drop_id=True))

    def rnd(c):
        return [round(c[0], 4), round(c[1], 4)] if isinstance(c[0], (int, float)) else [rnd(x) for x in c]
    for f in out["features"]:
        f["geometry"]["coordinates"] = rnd(f["geometry"]["coordinates"])
    return out


dists = gpd.read_file(V / "districts.gpkg")
pas = gpd.read_file(V / "protected_areas.gpkg")
dists_ll, pas_ll = dists.to_crs(4326), pas.to_crs(4326)
areas = [{"kind": "district", "name": n, "bounds": [[b[1], b[0]], [b[3], b[2]]]} for n, b in zip(dists_ll.district, dists_ll.bounds.values)]
pa_names = pas_ll.dissolve("NP_NAME").reset_index()
areas += [{"kind": "pa", "name": n, "bounds": [[b[1], b[0]], [b[3], b[2]]]} for n, b in zip(pa_names.NP_NAME, pa_names.bounds.values)]
about = {
    "weights": json.loads(weights.round(4).to_json(orient="records")),
    "funnel": json.loads(funnel.round(1).to_json(orient="records")),
    "report": report, "qa": {k: qa[k] for k in ("aoi_km2", "forest_km2", "osm_places", "settlement_pct_aoi", "perennial_water_km2_aoi",
                                                  "rain_aoi", "runoff_mm_mean", "A_mean_tha", "hsi_high_km2", "forest_beyond_settlement_buffer_pct")},
    "hsi_weights": json.loads(pd.read_csv(L / "habitat_model_weights.csv").to_json(orient="records")),
}
DATA = {"bounds": BOUNDS, "layers": layers, "eligible": eligible, "sites": sites, "scenarios": scen, "areas": areas,
        "districts": gj(dists, ["district"], .002), "pas": gj(pas, ["NP_NAME", "pa_label"], .001), "about": about, "colors": COLS}
(DOCS / "data.js").write_text("window.D=" + json.dumps(DATA, separators=(",", ":")) + ";", encoding="utf-8")
print("data.js", round((DOCS / "data.js").stat().st_size / 1e6, 2), "MB")
print("img", round(sum(p.stat().st_size for p in IMG.glob("*.png")) / 1e6, 1), "MB")
