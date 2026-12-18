"""Download Earth Engine and OpenStreetMap inputs for the Satkosia corridor water-site model.

Grid: the 40 m Albers equal-area grid of the Satkosia corridor forest maps (odisha_forest_maps/output),
so the forest type and canopy density maps line up cell for cell.
Re-running skips layers that already exist.
"""
import concurrent.futures as cf
import io
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject
from shapely.geometry import mapping

warnings.filterwarnings("ignore")

EE_PROJECT = os.environ["EE_PROJECT"]  # set this to your Google Cloud project ID
ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.parent / "SHARED WITH MR MANISH"
FOREST = ROOT.parent / "odisha_forest_maps" / "output"
OUT = ROOT / "outputs" / "01_gee"
OUT.mkdir(parents=True, exist_ok=True)
TILE = 1024
Y0, Y1 = 1996, 2025  # 30-year rainfall normal

ee.Initialize(project=EE_PROJECT)

with rasterio.open(FOREST / "forest_type_map.tif") as s:
    TRANSFORM, W, H, CRS_WKT, BOUNDS = s.transform, s.width, s.height, s.crs.to_wkt(), s.bounds
CRS_EE = ee.Projection(CRS_WKT)
REGION = ee.Geometry.Rectangle([BOUNDS.left, BOUNDS.bottom, BOUNDS.right, BOUNDS.top], CRS_EE, False)
AOI_LL = gpd.read_file(SRC / "Satkosia Corridor Plan extent.shp").to_crs(4326)
LL = [float(x) for x in AOI_LL.total_bounds]
REGION_LL = ee.Geometry.Rectangle([LL[0] - .2, LL[1] - .2, LL[2] + .2, LL[3] + .2])


def fetch_tile(img, col, row, w, h, tries=7):
    t = TRANSFORM * Affine.translation(col, row)
    req = {
        "expression": img,
        "fileFormat": "GEO_TIFF",
        "grid": {
            "dimensions": {"width": w, "height": h},
            "affineTransform": {"scaleX": t.a, "shearX": t.b, "translateX": t.c,
                                "shearY": t.d, "scaleY": t.e, "translateY": t.f},
            "crsWkt": CRS_WKT,
        },
    }
    for i in range(tries):
        try:
            raw = ee.data.computePixels(req)
            with rasterio.MemoryFile(io.BytesIO(raw)) as m, m.open() as s:
                return col, row, s.read(1, masked=True).filled(np.nan).astype("float32")
        except Exception as e:
            if i == tries - 1:
                raise RuntimeError(f"tile {col},{row}: {str(e)[:250]}")
            time.sleep(2 ** i + 1)


def download_coarse(name, img, factor=60):
    """Coarse layers (CHIRPS is ~5.5 km): one request on a 2.4 km grid, then bilinear resampling to 40 m."""
    path = OUT / f"{name}.tif"
    if path.exists():
        print("skip", name, flush=True)
        return
    t0 = time.time()
    w, h = -(-W // factor), -(-H // factor)
    ct = TRANSFORM * Affine.scale(factor)
    req = {"expression": ee.Image(img).toFloat().unmask(-9999, False), "fileFormat": "GEO_TIFF",
           "grid": {"dimensions": {"width": w, "height": h},
                    "affineTransform": {"scaleX": ct.a, "shearX": 0, "translateX": ct.c, "shearY": 0, "scaleY": ct.e, "translateY": ct.f},
                    "crsWkt": CRS_WKT}}
    raw = ee.data.computePixels(req)
    with rasterio.MemoryFile(io.BytesIO(raw)) as m, m.open() as s:
        small = s.read(1).astype("float32")
    small[small <= -9998] = np.nan
    arr = np.full((H, W), np.nan, dtype="float32")
    reproject(small, arr, src_transform=ct, src_crs=CRS_WKT, src_nodata=np.nan, dst_transform=TRANSFORM, dst_crs=CRS_WKT,
              dst_nodata=np.nan, resampling=Resampling.bilinear)
    with rasterio.open(path, "w", driver="GTiff", width=W, height=H, count=1, dtype="float32", crs=CRS_WKT,
                       transform=TRANSFORM, nodata=np.nan, compress="deflate", predictor=3, tiled=True) as d:
        d.write(arr, 1)
    v = arr[np.isfinite(arr)]
    print(f"{name}: {time.time()-t0:.0f}s (coarse) min={v.min():.1f} max={v.max():.1f}", flush=True)


def download(name, img, threads=10):
    path = OUT / f"{name}.tif"
    if path.exists():
        print("skip", name, flush=True)
        return
    t0 = time.time()
    img = ee.Image(img).toFloat().unmask(-9999, False)
    arr = np.full((H, W), np.nan, dtype="float32")
    jobs = [(c, r, min(TILE, W - c), min(TILE, H - r)) for r in range(0, H, TILE) for c in range(0, W, TILE)]
    with cf.ThreadPoolExecutor(threads) as ex:
        for c, r, a in ex.map(lambda j: fetch_tile(img, *j), jobs):
            arr[r:r + a.shape[0], c:c + a.shape[1]] = a
    arr[arr <= -9998] = np.nan
    with rasterio.open(path, "w", driver="GTiff", width=W, height=H, count=1, dtype="float32", crs=CRS_WKT,
                       transform=TRANSFORM, nodata=np.nan, compress="deflate", predictor=3, tiled=True) as d:
        d.write(arr, 1)
    v = arr[np.isfinite(arr)]
    print(f"{name}: {time.time()-t0:.0f}s valid={v.size/arr.size:.1%} "
          f"min={v.min() if v.size else 0:.3f} max={v.max() if v.size else 0:.3f}", flush=True)


def chirps_stack():
    c = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY").select("precipitation").filterBounds(REGION_LL)
    years = ee.List.sequence(Y0, Y1)

    def season(months=None):
        def f(y):
            q = c.filter(ee.Filter.calendarRange(y, y, "year"))
            if months:
                q = q.filter(ee.Filter.calendarRange(months[0], months[1], "month"))
            return q.sum().set("year", y)
        return ee.ImageCollection.fromImages(years.map(f))

    annual = season()
    return {
        "rain_annual_mm": annual.mean(),
        "rain_cv_pct": annual.reduce(ee.Reducer.stdDev()).divide(annual.mean()).multiply(100),
        "rain_monsoon_mm": season((6, 9)).mean(),
        "rain_dry_febmay_mm": season((2, 5)).mean(),
    }


def dem():
    for cid in ("COPERNICUS/DEM/GLO30_2024_1", "COPERNICUS/DEM/GLO30"):
        try:
            c = ee.ImageCollection(cid).filterBounds(REGION_LL).select("DEM")
            if c.size().getInfo() > 0:
                print("DEM source:", cid, flush=True)
                proj = c.first().projection()
                return c.mosaic().setDefaultProjection(proj).resample("bilinear"), cid
        except Exception:
            continue
    raise RuntimeError("No DEM")


def daily_series():
    p = OUT / "chirps_daily_aoi_mean.csv"
    if p.exists():
        return
    geom = ee.Geometry(json.loads(json.dumps(mapping(AOI_LL.union_all().simplify(.01)))))
    frames = []
    for y in range(Y0, Y1 + 1):
        c = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY").filterDate(f"{y}-01-01", f"{y+1}-01-01").select("precipitation")
        fc = c.map(lambda i: ee.Feature(None, {
            "date": i.date().format("YYYY-MM-dd"),
            "p": i.reduceRegion(ee.Reducer.mean(), geom, 5566).get("precipitation")}))
        rows = fc.reduceColumns(ee.Reducer.toList(2), ["date", "p"]).get("list").getInfo()
        frames.append(pd.DataFrame(np.array(rows).reshape(-1, 2), columns=["date", "rain_mm"]))
    d = pd.concat(frames)
    d["rain_mm"] = d["rain_mm"].astype(float)
    d.to_csv(p, index=False)
    print("daily rainfall rows", len(d), flush=True)


def osm_places():
    """Named villages, hamlets and towns from OpenStreetMap (Overpass API)."""
    p = OUT / "osm_places.geojson"
    if p.exists():
        return
    s, w, n, e = LL[1] - .1, LL[0] - .1, LL[3] + .1, LL[2] + .1
    q = f'[out:json][timeout:300];node["place"~"^(village|hamlet|town|city|suburb|isolated_dwelling)$"]({s},{w},{n},{e});out;'
    req = urllib.request.Request("https://overpass-api.de/api/interpreter",
                                 data=urllib.parse.urlencode({"data": q}).encode(),
                                 headers={"User-Agent": "water-site-analysis/1.0"})
    for i in range(4):
        try:
            js = json.load(urllib.request.urlopen(req, timeout=400))
            break
        except Exception as ex:
            print("overpass retry", ex, flush=True)
            time.sleep(30)
    rows = [{"name": el["tags"].get("name:en") or el["tags"].get("name", ""), "place": el["tags"]["place"],
             "lon": el["lon"], "lat": el["lat"]} for el in js["elements"]]
    g = gpd.GeoDataFrame(rows, geometry=gpd.points_from_xy([r["lon"] for r in rows], [r["lat"] for r in rows]), crs=4326)
    g.drop(columns=["lon", "lat"]).to_file(p, driver="GeoJSON")
    print("OSM places", len(g), g.place.value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    print(f"grid {W}x{H} cells", flush=True)
    try:
        osm_places()
    except Exception as e:
        print("FAILED osm", e, flush=True)
    d, dem_id = dem()
    layers = {"dem_m": d}
    layers.update(chirps_stack())
    ol = "OpenLandMap/SOL/SOL_{}/v02"
    layers.update({
        "soil_sand_pct": ee.Image(ol.format("SAND-WFRACTION_USDA-3A1A1A_M")).select("b0"),
        "soil_clay_pct": ee.Image(ol.format("CLAY-WFRACTION_USDA-3A1A1A_M")).select("b0"),
        "soil_oc_gkg": ee.Image(ol.format("ORGANIC-CARBON_USDA-6A1C_M")).select("b0").multiply(5),
    })
    g = ee.Image("JRC/GSW1_4/GlobalSurfaceWater")
    layers.update({"jrc_occurrence": g.select("occurrence"), "jrc_seasonality": g.select("seasonality")})
    layers["merit_upa_km2"] = ee.Image("MERIT/Hydro/v1_0_1").select("upa")
    layers["ghsl_built_m2"] = ee.Image("JRC/GHSL/P2023A/GHS_BUILT_S/2020").select("built_surface")
    roads = ee.FeatureCollection("projects/sat-io/open-datasets/GRIP4/South-East-Asia").filterBounds(REGION_LL)
    # GRIP4 road type: 1 highway, 2 primary, 3 secondary, 4 tertiary, 5 local
    layers["road_major"] = ee.Image(0).paint(roads.filter(ee.Filter.lte("GP_RTP", 3)), 1)
    layers["road_minor"] = ee.Image(0).paint(roads.filter(ee.Filter.gte("GP_RTP", 4)), 1)
    mines = ee.FeatureCollection("projects/sat-io/open-datasets/global-mining/global_mining_polygons").filterBounds(REGION_LL)
    layers["mine"] = ee.Image(0).paint(mines, 1)

    failed = []
    for n, i in layers.items():
        try:
            (download_coarse if n.startswith("rain") else download)(n, i)
        except Exception as e:
            failed.append(n)
            print("FAILED", n, str(e)[:300], flush=True)
    try:
        daily_series()
    except Exception as e:
        failed.append("daily")
        print("FAILED daily", str(e)[:300], flush=True)
    json.dump({"grid": "odisha_forest_maps 40 m Albers", "dem": dem_id, "rain_period": [Y0, Y1],
               "roads": "GRIP4 South-East-Asia", "mines": "Maus et al. global mining polygons", "settlements": "GHSL 2020 + OSM",
               "failed": failed}, open(OUT / "download_manifest.json", "w"), indent=1)
    print("DONE failed=", failed, flush=True)
    sys.exit(1 if failed else 0)
