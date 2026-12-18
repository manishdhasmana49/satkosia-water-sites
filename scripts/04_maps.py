"""Publication maps (300 dpi PNG) for the main variables and results."""
import json
import warnings
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from PIL import Image
from pyproj import Transformer
from scipy.ndimage import maximum_filter

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
L, V, R = [ROOT / "outputs" / x for x in ("02_layers", "02_vectors", "03_results")]
OUT = ROOT / "outputs" / "04_maps"
OUT.mkdir(parents=True, exist_ok=True)
INK, MUTED, GRID = "#1f2a24", "#5c6861", "#d9dfdb"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED, "axes.linewidth": .6,
                     "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
STEP = 6  # 240 m display cells

with rasterio.open(L / "aoi.tif") as s:
    aoi_full = s.read(1) > 0
    TR, CRS = s.transform, s.crs
dists = gpd.read_file(V / "districts.gpkg")
pas = gpd.read_file(V / "protected_areas.gpkg")
x0, y0, x1, y1 = dists.total_bounds
PAD = 4000
EXT = (x0 - PAD, x1 + PAD, y0 - PAD, y1 + PAD)
FULL_EXT = (TR.c, TR.c + TR.a * aoi_full.shape[1], TR.f + TR.e * aoi_full.shape[0], TR.f)
to_xy = Transformer.from_crs(4326, CRS, always_xy=True)
to_ll = Transformer.from_crs(CRS, 4326, always_xy=True)
aoi_small = aoi_full[::STEP, ::STEP]
SPC = {"tiger": ("Tiger", "#c2410c"), "elephant": ("Elephant", "#0b4f8a"), "both": ("Tiger and elephant", "#6d28d9")}


def load(name, folder=L):
    with rasterio.open(folder / f"{name}.tif") as s:
        a = s.read(1)
    if name in ("stream_order", "settlement", "mine"):  # keep thin features visible after downsampling
        a = maximum_filter(np.nan_to_num(a), STEP)
    a = a[::STEP, ::STEP].astype("float32")
    if name in ("runoff_mm", "stream_order", "upstream_area_ha", "twi"):
        with rasterio.open(L / "water_perennial.tif") as s:
            a = np.where(s.read(1)[::STEP, ::STEP] > 0, np.nan, a)
    return np.where(aoi_small, a, np.nan)


def graticule(ax):
    lo0, la0 = to_ll.transform(EXT[0], EXT[2])
    lo1, la1 = to_ll.transform(EXT[1], EXT[3])
    lons = np.arange(np.ceil(lo0 * 2) / 2, lo1, .5)
    lats = np.arange(np.ceil(la0 * 2) / 2, la1, .5)
    xt, yt = [], []
    for lo in lons:
        xx, yy = to_xy.transform(np.full(30, lo), np.linspace(la0 - .3, la1 + .3, 30))
        ax.plot(xx, yy, color=GRID, lw=.35, zorder=1)
        xt.append(np.interp(EXT[2], yy, xx))
    for la in lats:
        xx, yy = to_xy.transform(np.linspace(lo0 - .3, lo1 + .3, 30), np.full(30, la))
        ax.plot(xx, yy, color=GRID, lw=.35, zorder=1)
        yt.append(np.interp(EXT[0], xx, yy))
    ax.set_xticks(xt, [f"{v:.1f}°E" for v in lons], fontsize=6.5)
    ax.set_yticks(yt, [f"{v:.1f}°N" for v in lats], fontsize=6.5, rotation=90, va="center")
    ax.tick_params(length=2, width=.4, pad=1.5)


def furniture(ax):
    bx, by = EXT[1] - 120000, EXT[2] + 10000
    for i in range(4):
        ax.add_patch(Rectangle((bx + i * 25000, by), 25000, 2600, fc=INK if i % 2 == 0 else "white", ec=INK, lw=.4, zorder=8))
    for d in (0, 50, 100):
        ax.text(bx + d * 1000, by + 4000, f"{d}" + (" km" if d == 100 else ""), ha="center", va="bottom", fontsize=6, zorder=8)
    ax.annotate("N", xy=(.965, .95), xytext=(.965, .83), xycoords="axes fraction", ha="center", va="center", fontsize=8,
                fontweight="bold", arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9), zorder=8)


def frame(ax, pa=True):
    dists.boundary.plot(ax=ax, color="#2b332e", lw=.4, zorder=5)
    if pa:
        pas.boundary.plot(ax=ax, color="#b91c1c", lw=.55, zorder=6)
    ax.set_xlim(EXT[0], EXT[1])
    ax.set_ylim(EXT[2], EXT[3])
    ax.set_aspect("equal")
    graticule(ax)
    furniture(ax)


def finish(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=300, facecolor="white")
    plt.close(fig)
    compress(OUT / f"{name}.png")
    print(name, flush=True)


def compress(path):
    """256-colour PNG: maps use few colours, so this is visually lossless and about 3x smaller."""
    Image.open(path).convert("RGB").quantize(256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE).save(path, optimize=True)


def base(title, source):
    fig = plt.figure(figsize=(7.4, 5.6))
    ax = fig.add_axes([.06, .17, .91, .75])
    fig.text(.06, .955, title, fontsize=10.5, fontweight="bold", va="center")
    fig.text(.06, .018, f"Source: {source}. Red outlines: protected areas. Albers equal-area, 40 m analysis grid.",
             fontsize=5.8, color=MUTED)
    return fig, ax


def continuous(name, title, unit, source, layer, cmap="Blues", log=False, q=(2, 98), folder=L, vmin=None, vmax=None, extras=None):
    a = load(layer, folder)
    f = a[np.isfinite(a)]
    lo, hi = np.percentile(f[f > 0] if log else f, q)
    lo, hi = lo if vmin is None else vmin, hi if vmax is None else vmax
    hi = max(hi, lo + 1e-3)
    fig, ax = base(title, source)
    im = ax.imshow(a, extent=FULL_EXT, origin="upper", cmap=cmap, interpolation="nearest", zorder=2,
                   norm=LogNorm(max(lo, 1e-3), hi) if log else Normalize(lo, hi))
    frame(ax)
    if extras:
        extras(ax)
    cax = fig.add_axes([.27, .095, .46, .02])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
    cb.outline.set_linewidth(.4)
    cb.ax.tick_params(labelsize=6.5, length=2, width=.4)
    cb.set_label(unit, fontsize=7, labelpad=2)
    finish(fig, name)


def classed(name, title, source, layer, classes, folder=L, transform=None, extras=None, ncol=4):
    a = load(layer, folder)
    if transform:
        a = transform(a)
    vals = [c[0] for c in classes]
    cm = ListedColormap([c[2] for c in classes])
    norm = BoundaryNorm([v - .5 for v in vals] + [vals[-1] + .5], cm.N)
    fig, ax = base(title, source)
    ax.imshow(np.where(np.isin(a, vals), a, np.nan), extent=FULL_EXT, origin="upper", cmap=cm, norm=norm,
              interpolation="nearest", zorder=2)
    frame(ax)
    if extras:
        extras(ax)
    total = np.isin(a, vals).sum()
    h = [Patch(fc=c[2], ec="#6b746e", lw=.3, label=f"{c[1]} ({np.sum(a == c[0]) / total * 100:.1f}%)") for c in classes]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(.51, .04), ncol=min(ncol, len(h)), fontsize=6.1, frameon=False,
               handlelength=1.1, handleheight=.9, columnspacing=1.0)
    finish(fig, name)


PREF = [(1, "Very low", "#edf3df"), (2, "Low", "#c5dd9e"), (3, "Moderate", "#8fbf63"), (4, "High", "#4f9345"), (5, "Very high", "#1b5e33")]
CH, DEM, OLM = "CHIRPS v2.0 daily, 1996–2025", "Copernicus GLO-30 DEM", "OpenLandMap soil, 0 cm"
FM = "Satkosia corridor forest maps (Sentinel-2, 2026)"
SOIL = [(1, "<5 slight", "#fff1dc"), (2, "5–10 moderate", "#fdd08e"), (3, "10–20 high", "#f8a04b"), (4, "20–40 very high", "#d9601a"), (5, ">40 severe", "#8a2f07")]
tc = lambda a: np.where(np.isfinite(a), np.digitize(a, [5, 10, 20, 40]) + 1, np.nan)

continuous("01_elevation", "Elevation", "Elevation (m a.s.l.)", DEM, "dem_m", "YlOrBr")
continuous("02_slope", "Slope", "Slope (degrees)", DEM, "slope_deg", "Oranges", vmin=0, vmax=35)
continuous("03_rainfall_annual", "Mean annual rainfall", "Rainfall (mm/yr)", CH, "rain_annual_mm", "Blues", q=(0, 100))
continuous("04_rainfall_dry", "Mean dry-season rainfall (February–May)", "Rainfall (mm)", CH, "rain_dry_febmay_mm", "Blues", q=(0, 100))
classed("05_rusle_soil_loss", "RUSLE soil loss (t ha⁻¹ yr⁻¹)", "RUSLE, NDVI-based C factor", "rusle_A_tha", SOIL, transform=tc, ncol=5)
classed("06_catchment_soil_loss", "Mean upstream catchment soil loss (t ha⁻¹ yr⁻¹)", "RUSLE routed on D8 flow network",
        "catchment_soil_loss_tha", SOIL, transform=tc, ncol=5)
continuous("07_soil_clay", "Soil clay content", "Clay (%)", OLM, "soil_clay_pct", "Oranges", q=(0, 100))
continuous("08_runoff", "Mean annual surface runoff", "Runoff (mm/yr)", "SCS-CN with " + CH, "runoff_mm", "Blues", q=(1, 99))
ORD = [(i, str(i), c) for i, c in zip(range(1, 8), ["#d6e6f4", "#abd0e6", "#6faed6", "#3d8dc3", "#1a67ae", "#084a91", "#08306b"])]
classed("09_stream_order", "Strahler stream order (catchment ≥ 5 ha)", DEM + "; D8 flow routing", "stream_order", ORD, ncol=7)
continuous("10_distance_perennial_water", "Distance to perennial water", "Distance (m)", "JRC Global Surface Water; ESA WorldCover",
           "dist_perennial_water_m", "Blues_r", vmin=0, vmax=8000)
continuous("11_distance_settlements", "Distance to settlements", "Distance (m)", "GHSL 2020; ESA WorldCover; OpenStreetMap places",
           "dist_settlement_m", "Purples", vmin=0, vmax=5000)
continuous("12_distance_roads", "Distance to roads", "Distance (m)", "GRIP4 global roads", "dist_road_any_m", "Purples", vmin=0, vmax=5000)
continuous("13_distance_cropland", "Distance to cropland", "Distance (m)", FM + "; ESA WorldCover", "dist_cropland_m", "Purples", vmin=0, vmax=3000)
continuous("14_distance_mines", "Distance to mines", "Distance (km)", "Global mining polygons (Maus et al. 2022)", "dist_mine_m",
           "Purples", vmin=0, vmax=25000)
FT = [(1, "Semi-evergreen", "#003c30"), (2, "High-level Sal", "#00441b"), (3, "Moist low-level Sal", "#1b7837"), (4, "Valley Sal", "#01665e"),
      (5, "Dry Sal", "#5aae61"), (6, "Moist mixed deciduous", "#a6dba0"), (7, "Dry mixed deciduous", "#d9ef8b"), (8, "Bamboo brakes", "#b8a400"),
      (9, "Dry deciduous scrub", "#dfc27d"), (10, "Trees outside forest", "#bf812d"), (11, "Grassland", "#ffff99"), (12, "Agriculture", "#fbe3d0"),
      (13, "Built-up", "#d7191c"), (14, "Barren", "#bdbdbd"), (15, "Water", "#2c7fb8"), (16, "Wetland", "#7fcdbb")]
classed("15_forest_type", "Forest type (Champion & Seth)", FM, "forest_type", FT)
classed("16_forest_density", "Forest canopy density (FSI classes)", FM, "forest_density_class",
        [(1, "Very dense", "#00441b"), (2, "Moderately dense", "#238b45"), (3, "Open", "#74c476"), (4, "Scrub", "#d9f0a3"),
         (5, "Non-forest", "#f2e6c9"), (6, "Water", "#2c7fb8")], ncol=6)
classed("17_protection", "Protected-area zonation", "Protected Area-Corridor Plan",
        "protection", [(2, "Sanctuary / elephant reserve", "#8fbf63"), (3, "Tiger reserve buffer", "#e8c37a"), (4, "Tiger reserve core", "#1b5e33")],
        transform=lambda a: np.where(a > 0, a, np.nan))
classed("18_tiger_habitat", "Tiger habitat suitability (knowledge-based)", "This study; see habitat_model_weights.csv", "hsi_tiger_class", PREF, ncol=5)
classed("19_elephant_habitat", "Elephant habitat suitability (knowledge-based)", "This study; see habitat_model_weights.csv", "hsi_elephant_class", PREF, ncol=5)
for i, sp in enumerate(("tiger", "elephant", "both")):
    continuous(f"{20 + i}_suitability_{sp}", f"Water-site suitability: {SPC[sp][0].lower()}", "AHP suitability score (0–100)",
               "This study", f"suitability_{sp}", "YlGnBu", folder=R, q=(1, 99.5))

# Final sites per species
STR = {"Percolation tank / earthen pond": ("o", "#0b4f8a"), "Check dam / stop dam": ("s", "#c2410c"), "Water hole / saucer pond": ("^", "#6d28d9")}
for i, sp in enumerate(("tiger", "elephant", "both")):
    g = gpd.read_file(R / f"sites_{sp}_2km_final.gpkg")
    e = load(f"eligible_{sp}_2km", R)
    fig, ax = base(f"Candidate water-conservation sites: {SPC[sp][0].lower()} (2 km settlement buffer)",
                   "This study. Priority 1 sites by structure; other candidates in grey")
    ax.imshow(np.where(aoi_small, .1, np.nan), extent=FULL_EXT, cmap="Greys", vmin=0, vmax=1, zorder=1, interpolation="nearest")
    ax.imshow(np.where(e > 0, 1, np.nan), extent=FULL_EXT, cmap=ListedColormap(["#cfe5c6"]), interpolation="nearest", zorder=2)
    frame(ax)
    rest = g[g.priority != "Priority 1"]
    ax.scatter(rest.geometry.x, rest.geometry.y, s=2, c="#8a948e", lw=0, zorder=7)
    top = g[g.priority == "Priority 1"]
    for k, (mk, c) in STR.items():
        t = top[top.structure == k]
        ax.scatter(t.geometry.x, t.geometry.y, s=14, marker=mk, c=c, edgecolors="white", linewidths=.3, zorder=9)
    h = [Line2D([], [], marker=mk, ls="", mfc=c, mec="white", ms=5, label=k) for k, (mk, c) in STR.items()]
    h += [Line2D([], [], marker="o", ls="", mfc="#8a948e", mec="none", ms=3, label=f"Other candidates ({len(rest)})"),
          Patch(fc="#cfe5c6", label="Eligible land")]
    fig.legend(handles=h, loc="lower center", bbox_to_anchor=(.51, .04), ncol=5, fontsize=6.1, frameon=False)
    finish(fig, f"{23 + i}_final_sites_{sp}")

# Scenario comparison chart
scen = pd.read_csv(R / "scenario_summary.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.0))
fig.subplots_adjust(left=.08, right=.98, top=.82, bottom=.17, wspace=.28)
fig.text(.08, .94, "Effect of the settlement buffer", fontsize=10.5, fontweight="bold")
for sp, (lab, col) in SPC.items():
    s = scen[scen.species == sp]
    axs[0].plot(s.buffer_km, s.sites, marker="o", color=col, label=lab, lw=1.4, ms=4)
    axs[1].plot(s.buffer_km, s.eligible_land_km2, marker="o", color=col, label=lab, lw=1.4, ms=4)
for ax, t in zip(axs, ("Candidate sites", "Eligible land (km²)")):
    ax.set_title(t, fontsize=8, loc="left")
    ax.set_xlabel("Settlement buffer (km)", fontsize=7)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.grid(alpha=.3, lw=.4)
    ax.spines[["top", "right"]].set_visible(False)
axs[0].legend(fontsize=6.5, frameon=False)
finish(fig, "26_scenario_comparison")
print(json.dumps({"maps": len(list(OUT.glob("*.png")))}))
