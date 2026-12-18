"""Align layers to the 40 m grid; derive hydrology, SCS-CN runoff, RUSLE, disturbance distances,
protected-area zonation and knowledge-based tiger and elephant habitat suitability."""
import json
import warnings
from pathlib import Path

import geopandas as gpd
import numba as nb
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy import ndimage as ndi

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT.parent / "SHARED WITH MR MANISH"
FOREST = ROOT.parent / "odisha_forest_maps" / "output"
WC_CACHE = ROOT.parent / "odisha_forest_maps" / "cache" / "worldcover_40m.npy"
G = ROOT / "outputs" / "01_gee"
L = ROOT / "outputs" / "02_layers"
V = ROOT / "outputs" / "02_vectors"
L.mkdir(parents=True, exist_ok=True)
V.mkdir(parents=True, exist_ok=True)
CELL = 40.0
DISTRICT_NAMES = {"KALAHANDI": "Kalahandi", "KANDHAMAL": "Kandhamal", "SUBARNAPUR": "Subarnapur",
                  "BOLANGIR (BALANGIR)": "Balangir", "KEONJHAR (KENDUJHAR)": "Kendujhar", "MAYURBHANJ": "Mayurbhanj",
                  "NUAPARHA": "Nuapada", "ANUGUL": "Anugul", "CUTTACK": "Cuttack", "DHENKANAL": "Dhenkanal",
                  "NAYAGARH": "Nayagarh", "BAUDH (BAUDA)": "Baudh"}

with rasterio.open(FOREST / "forest_type_map.tif") as s:
    PROFILE = s.profile.copy()
    T, H, W, CRS = s.transform, s.height, s.width, s.crs
    ftype = s.read(1)
PROFILE.update(dtype="float32", nodata=np.nan, compress="deflate", predictor=3, tiled=True, count=1)


def rd(path):
    with rasterio.open(path) as s:
        return s.read(1)


def gee(name):
    return rd(G / f"{name}.tif").astype("float32")


def save(name, a):
    with rasterio.open(L / f"{name}.tif", "w", **PROFILE) as d:
        d.write(np.asarray(a, dtype="float32"), 1)


def burn(pairs, fill=0, all_touched=False):
    return rasterize(pairs, out_shape=(H, W), transform=T, fill=fill, dtype="int32", all_touched=all_touched)


def edt(mask_true_is_feature):
    return ndi.distance_transform_edt(~mask_true_is_feature, sampling=CELL).astype("float32")


def drop_small(mask, min_cells=3):
    """Remove connected patches smaller than about 0.5 ha (3 cells at 40 m)."""
    lab, n = ndi.label(mask, structure=np.ones((3, 3)))
    if n == 0:
        return mask
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    return (sizes >= min_cells)[lab]


def disk_mean(a, radius_m, block=10):
    """Mean of a 0-1 layer in a circular window, computed on a 400 m block grid for speed."""
    h2, w2 = -(-H // block), -(-W // block)
    pad = np.zeros((h2 * block, w2 * block), "float32")
    pad[:H, :W] = a
    coarse = pad.reshape(h2, block, w2, block).mean(axis=(1, 3))
    r = int(round(radius_m / (CELL * block)))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    k = ((yy ** 2 + xx ** 2) <= r * r).astype("float32")
    k /= k.sum()
    sm = ndi.convolve(coarse, k, mode="constant")
    sm = ndi.zoom(sm, block, order=1)[:H, :W]
    return sm.astype("float32")


# ------------------------------------------------------------------ hydrology kernels (as in the Lemru workflow)
@nb.njit(cache=True)
def priority_flood(z, eps=1e-3):
    h, w = z.shape
    n = h * w
    f = z.ravel().copy()
    closed = np.zeros(n, dtype=np.bool_)
    keys = np.empty(n + 1, dtype=np.float64)
    vals = np.empty(n + 1, dtype=np.int64)
    size = 0
    dr = np.array([-1, -1, -1, 0, 0, 1, 1, 1])
    dc = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    for r in range(h):
        for c in range(w):
            if r == 0 or c == 0 or r == h - 1 or c == w - 1:
                i = r * w + c
                closed[i] = True
                k = f[i]
                p = size
                size += 1
                while p > 0:
                    q = (p - 1) // 2
                    if keys[q] <= k:
                        break
                    keys[p] = keys[q]
                    vals[p] = vals[q]
                    p = q
                keys[p] = k
                vals[p] = i
    while size > 0:
        i = vals[0]
        zi = keys[0]
        size -= 1
        k = keys[size]
        v = vals[size]
        p = 0
        while True:
            l = 2 * p + 1
            if l >= size:
                break
            if l + 1 < size and keys[l + 1] < keys[l]:
                l += 1
            if keys[l] >= k:
                break
            keys[p] = keys[l]
            vals[p] = vals[l]
            p = l
        if size > 0:
            keys[p] = k
            vals[p] = v
        r, c = i // w, i % w
        for d in range(8):
            rr, cc = r + dr[d], c + dc[d]
            if rr < 0 or cc < 0 or rr >= h or cc >= w:
                continue
            j = rr * w + cc
            if closed[j]:
                continue
            closed[j] = True
            if f[j] <= zi:
                f[j] = zi + eps
            k2 = f[j]
            p = size
            size += 1
            while p > 0:
                q = (p - 1) // 2
                if keys[q] <= k2:
                    break
                keys[p] = keys[q]
                vals[p] = vals[q]
                p = q
            keys[p] = k2
            vals[p] = j
    return f.reshape(h, w)


@nb.njit(cache=True)
def d8_receivers(f, cell):
    h, w = f.shape
    rec = np.full(h * w, -1, dtype=np.int64)
    dr = np.array([-1, -1, -1, 0, 0, 1, 1, 1])
    dc = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dist = np.array([1.41421356, 1., 1.41421356, 1., 1., 1.41421356, 1., 1.41421356]) * cell
    for r in range(1, h - 1):
        for c in range(1, w - 1):
            best, target = 0.0, -1
            for d in range(8):
                s = (f[r, c] - f[r + dr[d], c + dc[d]]) / dist[d]
                if s > best:
                    best, target = s, (r + dr[d]) * w + c + dc[d]
            rec[r * w + c] = target
    return rec


@nb.njit(cache=True)
def accumulate(order, rec, weight):
    acc = weight.copy()
    for i in order:
        j = rec[i]
        if j >= 0:
            acc[j] += acc[i]
    return acc


@nb.njit(cache=True)
def strahler(order, rec, stream):
    n = rec.size
    so = np.zeros(n, dtype=np.int8)
    mx = np.zeros(n, dtype=np.int8)
    cnt = np.zeros(n, dtype=np.int8)
    for i in order:
        if not stream[i]:
            continue
        so[i] = 1 if mx[i] == 0 else (mx[i] + 1 if cnt[i] >= 2 else mx[i])
        j = rec[i]
        if j >= 0 and stream[j]:
            if so[i] > mx[j]:
                mx[j], cnt[j] = so[i], 1
            elif so[i] == mx[j]:
                cnt[j] += 1
    return so


# ------------------------------------------------------------------ study area, districts, protected areas
print("study area and protected areas", flush=True)
dist = gpd.read_file(SRC / "Satkosia Corridor Plan extent.shp")
dist["geometry"] = dist.geometry.make_valid()
dist = dist.to_crs(CRS)
dist["district_id"] = np.arange(1, len(dist) + 1)  # same order and codes as odisha_forest_maps/districts.tif
dist["district"] = dist.District.map(DISTRICT_NAMES)
dist[["district_id", "district", "geometry"]].to_file(V / "districts.gpkg")
district_id = rd(FOREST / "districts.tif").astype("int32")
aoi = district_id > 0
save("aoi", aoi)
save("district_id", district_id)

pas = gpd.read_file(SRC / "Protected Area-Corridor Plan.shp")
pas["geometry"] = pas.geometry.force_2d().make_valid()
pas = pas.to_crs(CRS)
pas = pas[pas.intersects(dist.union_all().buffer(5000))].reset_index(drop=True)
# Protection class: 4 tiger reserve core, 3 tiger reserve buffer, 2 wildlife sanctuary / elephant reserve
pas["protection"] = np.select([pas.Legal_Stat.str.contains("Core"), pas.Legal_Stat.str.contains("Buffer")], [4, 3], 2)
pas["pa_label"] = [f"{n} ({'core' if p == 4 else 'buffer' if p == 3 else s.lower()})".replace("rerserve", "reserve")
                   for n, p, s in zip(pas.NP_NAME, pas.protection, pas.Legal_Stat)]
pas["pa_id"] = np.arange(1, len(pas) + 1)
pas[["pa_id", "NP_NAME", "Legal_Stat", "protection", "pa_label", "geometry"]].to_file(V / "protected_areas.gpkg")
order_ = pas.sort_values("protection")  # paint higher protection last
protection = burn(zip(order_.geometry, order_.protection))
pa_id = burn(zip(order_.geometry, order_.pa_id))
save("protection", np.where(aoi, protection, np.nan))
save("pa_id", pa_id)

# ------------------------------------------------------------------ land cover, forest, vegetation
print("land cover and forest", flush=True)
wc = np.load(WC_CACHE)
dens = rd(FOREST / "forest_cover_density_classes.tif")
canopy = rd(FOREST / "canopy_density_percent.tif").astype("float32")
ndvi_dry = rd(FOREST / "ndvi_dry_season.tif").astype("float32")  # Apr-May 2026
ndvi_feb = rd(FOREST / "ndvi_density_season.tif").astype("float32")  # Feb-Mar 2026
save("forest_type", np.where(aoi, ftype, np.nan))
save("forest_density_class", np.where(aoi, dens, np.nan))
save("canopy_pct", np.where(aoi, np.nan_to_num(canopy), np.nan))
save("ndvi_dry_aprmay", ndvi_dry)
save("ndvi_febmar", ndvi_feb)
forest = np.isin(dens, [1, 2, 3])  # FSI forest: canopy >= 10 %
natural = np.isin(ftype, [1, 2, 3, 4, 5, 6, 7, 8, 9, 11])  # forest, scrub and grassland (no TOF, crop, built)
forest_3km = disk_mean(forest, 3000)
forest_5km = disk_mean(forest, 5000)
save("forest_frac_3km", forest_3km)
save("forest_frac_5km", forest_5km)

# ------------------------------------------------------------------ settlements, roads, mines, cropland
print("disturbance layers", flush=True)
ghsl = gee("ghsl_built_m2")  # built surface m2 per 100 m cell
built = drop_small((ftype == 13) | (wc == 50) | (np.nan_to_num(ghsl) >= 500))
places = gpd.read_file(G / "osm_places.geojson").to_crs(CRS)
places = places[places.place.isin(["village", "hamlet", "town", "city", "suburb", "isolated_dwelling"])].drop_duplicates("geometry")
places.to_file(V / "osm_places.gpkg")
pc, pr = (~T) * (places.geometry.x.values, places.geometry.y.values)
pc, pr = pc.astype(int), pr.astype(int)
ok = (pc >= 0) & (pc < W) & (pr >= 0) & (pr < H)
village_pt = np.zeros((H, W), bool)
village_pt[pr[ok], pc[ok]] = True
settlement = built | village_pt
d_settle = edt(settlement)
save("settlement", settlement)
save("dist_settlement_m", d_settle)
save("dist_village_point_m", edt(village_pt))
save("ghsl_built_m2", ghsl)

road_major = np.nan_to_num(gee("road_major")) > 0
road_minor = np.nan_to_num(gee("road_minor")) > 0
save("dist_road_major_m", edt(road_major))
save("dist_road_minor_m", edt(road_minor))
save("dist_road_any_m", edt(road_major | road_minor))
mine = np.nan_to_num(gee("mine")) > 0
save("mine", mine)
save("dist_mine_m", edt(mine))
crop = drop_small((ftype == 12) | (wc == 40), 6)
save("dist_cropland_m", edt(crop))

# ------------------------------------------------------------------ terrain and flow
print("hydrology", flush=True)
dem = gee("dem_m").astype("float64")
dem = np.where(np.isfinite(dem), dem, 0.0)  # sea / no data acts as an outlet at sea level
smooth = ndi.gaussian_filter(dem, 1.0)  # reduces canopy/radar noise in the surface model
del dem
gy, gx = np.gradient(smooth, CELL)
slope_rad = np.arctan(np.hypot(gx, gy)).astype("float32")
del gx, gy
slope_deg = np.degrees(slope_rad)
save("dem_m", smooth)
save("slope_deg", slope_deg)

filled = priority_flood(smooth)
rec = d8_receivers(filled, CELL)
order = np.argsort(filled.ravel(), kind="stable")[::-1]
del filled
acc = accumulate(order, rec, np.ones(H * W))
upa_ha = (acc * CELL ** 2 / 1e4).reshape(H, W).astype("float32")
save("upstream_area_ha", upa_ha)
stream = upa_ha.ravel() >= 5.0
so = strahler(order, rec, stream).reshape(H, W)
del stream
save("stream_order", so)
save("dist_stream_m", edt(so > 0))
sca = acc.reshape(H, W) * CELL
twi = np.log(sca / np.maximum(np.tan(slope_rad), 0.001)).astype("float32")
save("twi", twi)
del sca, twi

# ------------------------------------------------------------------ existing water
occ, sea = gee("jrc_occurrence"), gee("jrc_seasonality")
perennial = drop_small((np.nan_to_num(sea) >= 9) | (np.nan_to_num(occ) >= 50) | (wc == 80), 3)
any_water = perennial | (np.nan_to_num(occ) > 0) | (wc == 80) | (ftype == 15)
save("water_perennial", perennial)
save("water_any", any_water)
d_water = edt(perennial)
save("dist_perennial_water_m", d_water)
del sea


# ------------------------------------------------------------------ rainfall and soil gap-fill
def fill_nearest(a):
    idx = ndi.distance_transform_edt(~np.isfinite(a), return_distances=False, return_indices=True)
    return a[tuple(idx)]


print("rain, soil, RUSLE, runoff", flush=True)
rain = fill_nearest(gee("rain_annual_mm"))
for n_ in ["rain_annual_mm", "rain_cv_pct", "rain_monsoon_mm", "rain_dry_febmay_mm"]:
    save(n_, gee(n_))
sand, clay, oc = [fill_nearest(gee(x)) for x in ("soil_sand_pct", "soil_clay_pct", "soil_oc_gkg")]
silt = np.clip(100 - sand - clay, 0, 100)
save("soil_sand_pct", sand)
save("soil_clay_pct", clay)
save("soil_silt_pct", silt)
save("soil_oc_gkg", oc)

# ------------------------------------------------------------------ RUSLE (same equations as Lemru)
R = np.where(rain > 850, 587.8 - 1.219 * rain + 0.004105 * rain ** 2, 0.0483 * rain ** 1.61).astype("float32")
ocp = np.clip(oc / 10.0, 0, 4.0)
sn = 1 - sand / 100
K = ((0.2 + 0.3 * np.exp(-0.256 * sand * (1 - silt / 100)))
     * (silt / np.maximum(clay + silt, 1)) ** 0.3
     * (1 - 0.25 * ocp / (ocp + np.exp(3.72 - 2.95 * ocp)))
     * (1 - 0.7 * sn / (sn + np.exp(-5.51 + 22.9 * sn))) * 0.1317).astype("float32")
del ocp, sn, silt
As = np.minimum(acc.reshape(H, W) * CELL, 300.0)
LS = ((As / 22.13) ** 0.4 * (np.sin(slope_rad) / 0.0896) ** 1.3).astype("float32")
del As
# C: van der Knijff et al. (2000) from Feb-Mar NDVI (before deciduous leaf fall peaks)
nd = np.clip(np.nan_to_num(ndvi_feb), 0, 0.95)
C = np.clip(np.exp(-2 * nd / (1 - nd)), 0.001, 1).astype("float32")
del nd
sp = np.tan(slope_rad) * 100
Pf = np.ones((H, W), dtype="float32")
cr = (ftype == 12) | (wc == 40)
Pf[cr] = np.select([sp[cr] < 2, sp[cr] < 7, sp[cr] < 12, sp[cr] < 18, sp[cr] < 24], [0.6, 0.5, 0.6, 0.8, 0.9], 1.0)
del sp
nonsoil = perennial | np.isin(wc, [50, 80]) | np.isin(ftype, [13, 15])
soil_loss = np.where(nonsoil, 0, R * K * LS * C * Pf).astype("float32")
for n_, a in [("rusle_R", R), ("rusle_K", K), ("rusle_LS", LS), ("rusle_C", C), ("rusle_P", Pf), ("rusle_A_tha", soil_loss)]:
    save(n_, a)
# Sensitivity: land-cover lookup C factor (NDVI-based C is known to be high under deciduous canopy)
C_table = np.select([dens == 1, dens == 2, dens == 3, dens == 4, ftype == 12, ftype == 11, ftype == 14],
                    [0.003, 0.006, 0.02, 0.08, 0.25, 0.05, 0.45], C).astype("float32")
soil_loss_alt = np.where(nonsoil, 0, R * K * LS * C_table * Pf).astype("float32")
save("rusle_A_tableC_tha", soil_loss_alt)
del LS, C_table, Pf

# SCS-CN: daily rainfall over the study area gives the runoff ratio of each curve number
daily = pd.read_csv(G / "chirps_daily_aoi_mean.csv").rain_mm.fillna(0).values


def runoff_ratio(cn):
    if cn >= 99.5:
        return 1.0
    S = 25400 / cn - 254
    q = np.where(daily > .2 * S, (daily - .2 * S) ** 2 / (daily + .8 * S), 0)
    return q.sum() / daily.sum()


hsg = np.select([(clay < 10) & (sand > 85), (clay < 20) & (sand > 50), clay < 40], [0, 1, 2], 3).astype("int8")
CN = {10: (30, 55, 70, 77), 20: (35, 56, 70, 77), 30: (49, 69, 79, 84), 40: (67, 78, 85, 89),
      50: (77, 85, 90, 92), 60: (77, 86, 91, 94), 80: (100, 100, 100, 100), 90: (98, 98, 98, 98), 95: (98, 98, 98, 98)}
cn = np.full((H, W), 70, dtype="float32")
for cls, vals in CN.items():
    m = wc == cls
    cn[m] = np.array(vals, dtype="float32")[hsg[m]]
lut = np.array([runoff_ratio(x) if x > 0 else 0 for x in range(0, 101)])
ratio = lut[cn.astype(int)].astype("float32")
Q = (rain * ratio).astype("float32")
save("hsg", hsg + 1)
save("curve_number", cn)
save("runoff_mm", Q)
del cn, hsg

up_q = accumulate(order, rec, Q.ravel().astype("float64")) / acc
save("catchment_runoff_mm", up_q.reshape(H, W))
del up_q
up_a = accumulate(order, rec, soil_loss.ravel().astype("float64")) / acc
save("catchment_soil_loss_tha", up_a.reshape(H, W))
del up_a
up_alt = accumulate(order, rec, soil_loss_alt.ravel().astype("float64")) / acc
save("catchment_soil_loss_tableC_tha", up_alt.reshape(H, W))
del up_alt, rec, order, acc


# ------------------------------------------------------------------ habitat suitability (knowledge-based, 0-1)
def up(a, lo, hi):
    return np.clip((a - lo) / (hi - lo), 0, 1).astype("float32")


def down(a, lo, hi):
    return 1 - up(a, lo, hi)


print("habitat suitability", flush=True)
# forest type codes: 1 semi-evergreen, 2 high-level Sal, 3 moist low-level Sal, 4 valley Sal, 5 dry Sal,
# 6 moist mixed deciduous, 7 dry mixed deciduous, 8 bamboo, 9 scrub, 10 trees outside forest, 11 grassland,
# 12 agriculture, 13 built-up, 14 barren, 15 water, 16 wetland
FT_ELEPHANT = np.array([0, .7, .7, .9, 1., .75, 1., .8, 1., .4, .2, .6, .15, 0, .05, .3, .6], "float32")
FT_TIGER = np.array([0, .9, .9, .9, 1., .75, .9, .75, .85, .35, .15, .6, .05, 0, .1, .3, .5], "float32")
# density codes: 1 VDF, 2 MDF, 3 OF, 4 scrub, 5 non-forest, 6 water
DC_ELEPHANT = np.array([0, .8, 1., .85, .45, .1, .2], "float32")
DC_TIGER = np.array([0, 1., .9, .6, .25, .05, .2], "float32")
PROT_ELEPHANT = np.array([.4, .4, 1., .9, .9], "float32")  # outside, -, WLS/ER, TR buffer, TR core
PROT_TIGER = np.array([.2, .2, .6, .75, 1.], "float32")
ft_c = np.clip(ftype, 0, 16)
dc_c = np.clip(dens, 0, 6)
d_major, d_any = rd(L / "dist_road_major_m.tif"), rd(L / "dist_road_any_m.tif")
elev = smooth.astype("float32")
del smooth
H_E = {
    "Forest type preference": (FT_ELEPHANT[ft_c], .25),
    "Canopy density preference": (DC_ELEPHANT[dc_c], .10),
    "Forest connectivity (3 km)": (up(forest_3km, .1, .7), .15),
    "Gentle terrain": (down(slope_deg, 10, 30), .15),
    "Elevation": (down(elev, 600, 1000), .05),
    "Settlement distance": (up(d_settle, 500, 3000), .10),
    "Major-road distance": (up(d_major, 200, 2000), .05),
    "Protection status": (PROT_ELEPHANT[protection], .15),
}
H_T = {
    "Forest type preference": (FT_TIGER[ft_c], .15),
    "Canopy density preference": (DC_TIGER[dc_c], .20),
    "Forest core area (5 km)": (up(forest_5km, .2, .8), .20),
    "Settlement distance": (up(d_settle, 1000, 5000), .15),
    "Road distance": (up(d_any, 500, 3000), .10),
    "Protection status": (PROT_TIGER[protection], .15),
    "Rugged-terrain penalty": (down(slope_deg, 25, 45), .05),
}
unusable = settlement | perennial | np.isin(ftype, [13, 15])
for tag, spec in (("elephant", H_E), ("tiger", H_T)):
    hsi = np.zeros((H, W), "float32")
    for a, w in spec.values():
        hsi += a * w
    hsi = np.where(unusable, 0, hsi)
    save(f"hsi_{tag}", np.where(aoi, hsi, np.nan))
    save(f"hsi_{tag}_class", np.where(aoi, np.digitize(hsi, [.2, .4, .6, .8]) + 1, np.nan))
pd.DataFrame([{"species": s, "criterion": k, "weight": w} for s, spec in (("elephant", H_E), ("tiger", H_T))
              for k, (_, w) in spec.items()]).to_csv(L / "habitat_model_weights.csv", index=False)
hsi_t, hsi_e = rd(L / "hsi_tiger.tif"), rd(L / "hsi_elephant.tif")

# ------------------------------------------------------------------ QA
merit = np.nan_to_num(gee("merit_upa_km2"))  # NaN would spread through the maximum filter
small = aoi & (merit >= 1) & (merit <= 10)  # MERIT channel cells with 1-10 km2 catchment
ours = ndi.maximum_filter(upa_ha / 100, 7)[small]
cell_km2 = CELL ** 2 / 1e6
qa = {
    "aoi_km2": float(aoi.sum() * cell_km2),
    "forest_km2": float((forest & aoi).sum() * cell_km2),
    "pa_km2_in_aoi": {lab: float(((pa_id == i) & aoi).sum() * cell_km2) for i, lab in zip(pas.pa_id, pas.pa_label)},
    "osm_places": int(ok.sum()), "settlement_km2": float((settlement & aoi).sum() * cell_km2),
    "settlement_pct_aoi": float(settlement[aoi].mean() * 100),
    "area_beyond_settlement_buffer_pct": {f"{d}km": float((d_settle[aoi] >= d * 1000).mean() * 100) for d in (1, 2, 3, 4, 5)},
    "forest_beyond_settlement_buffer_pct": {f"{d}km": float((d_settle[aoi & forest] >= d * 1000).mean() * 100) for d in (1, 2, 3, 4, 5)},
    "road_major_km": float(road_major[aoi].sum() * CELL / 1000), "road_minor_km": float(road_minor[aoi].sum() * CELL / 1000),
    "mine_km2": float((mine & aoi).sum() * cell_km2),
    "merit_check_1_10km2": {"n": int(small.sum()), "median_ratio": float(np.median(ours / merit[small])),
                            "within_factor2_pct": float((np.abs(np.log2(ours / merit[small])) < 1).mean() * 100)},
    "rain_aoi": [float(rain[aoi].min()), float(rain[aoi].mean()), float(rain[aoi].max())],
    "perennial_water_km2_aoi": float(perennial[aoi].sum() * cell_km2),
    "slope_deg_pct": [float(x) for x in np.percentile(slope_deg[aoi], [10, 50, 90])],
    "R_mean": float(R[aoi].mean()), "K_mean": float(K[aoi].mean()), "C_median": float(np.median(C[aoi])),
    "A_mean_tha": float(soil_loss[aoi].mean()), "A_mean_tableC_tha": float(soil_loss_alt[aoi].mean()),
    "A_pct": [float(x) for x in np.percentile(soil_loss[aoi], [50, 90, 99])],
    "A_class_pct": {k_: float(v * 100) for k_, v in zip(["<5", "5-10", "10-20", "20-40", ">40"],
                                                        np.histogram(soil_loss[aoi], [0, 5, 10, 20, 40, 1e9])[0] / aoi.sum())},
    "runoff_mm_mean": float(Q[aoi].mean()), "runoff_ratio_mean": float(ratio[aoi].mean()),
    "hsi_mean": {"tiger": float(hsi_t[aoi].mean()), "elephant": float(hsi_e[aoi].mean())},
    "hsi_high_km2": {"tiger": float((hsi_t[aoi] >= .6).sum() * cell_km2), "elephant": float((hsi_e[aoi] >= .6).sum() * cell_km2)},
}
json.dump(qa, open(L / "qa_preprocess.json", "w"), indent=1)
print(json.dumps(qa, indent=1), flush=True)
