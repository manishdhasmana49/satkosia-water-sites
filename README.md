# Satkosia corridor water-conservation sites for tigers and elephants

Author: [manishdhasmana49](https://github.com/manishdhasmana49)

An interactive map and reproducible GIS workflow for finding candidate water-conservation sites for **tigers** and **elephants** across the Satkosia Corridor Plan area, Odisha, India. The area covers 12 districts (69,075 km²): Anugul, Balangir, Baudh, Cuttack, Dhenkanal, Kalahandi, Kandhamal, Kendujhar, Mayurbhanj, Nayagarh, Nuapada and Subarnapur. It includes Similipal and Satkosia Tiger Reserves, the Mahanadi Elephant Reserve and the Sunabeda, Kotagarh and Karlapat sanctuaries.

The workflow repeats the [Lemru Elephant Reserve analysis](https://github.com/manishdhasmana49/lemru-water-sites) and extends it to two species.

The sites are desk-based candidates. Each one needs field checks of soil, seepage, dam feasibility, land status and animal movement before any construction.

## Interactive map

**https://manishdhasmana49.github.io/satkosia-water-sites/**

The website is in [`docs/`](docs/). You can:
- switch between tiger, elephant and both species;
- compare 1–5 km settlement buffers;
- filter sites by protected area or district;
- switch between 19 map layers;
- inspect each candidate site;
- read the method and results summary.

## Report

The full report, written for publication, is in [`report/`](report/):
- [`REPORT.md`](report/REPORT.md) reads on GitHub;
- the [Word version](report/Satkosia_Corridor_Water_Sites_Report.docx) can be edited;
- the [PDF version](report/Satkosia_Corridor_Water_Sites_Report.pdf) is ready to share.

Rebuild the Word and PDF files with `python scripts/06_report.py`, which needs pandoc and LibreOffice.

## Method

1. Align all layers to the 40 m equal-area grid of the corridor [forest-type and canopy-density maps](https://github.com/manishdhasmana49/satkosia-forest-vegetation-map).
2. Model drainage (D8 flow), SCS-CN runoff and RUSLE soil loss, using the same equations as Lemru.
3. Map rule-based (knowledge-based) habitat suitability for each species. The inputs are forest type, canopy density, forest extent, terrain, distance from settlements and roads, and protection status. The weights are in `outputs/03_results/habitat_model_weights.csv`.
4. Exclude land that fails the limits for settlement distance, slope (≤ 11.3°), soil loss (≤ 40 t/ha/yr), mines (≥ 1 km), roads, land cover or existing water. Two species-specific rules follow:
   - Tiger sites must be in forest (canopy ≥ 10%) with at least 40% forest within 5 km.
   - Elephant sites must have at least 30% forest within 3 km, so that new water does not draw herds into farmland.
5. Score the remaining drainage lines (5–1,000 ha catchment) with species-specific AHP weights in four groups:
   - water availability;
   - species need and use;
   - terrain and erosion;
   - human disturbance.

   The tiger model gives more weight to disturbance; the elephant model gives more weight to cropland distance within the disturbance group. The "both" score is the geometric mean of the two species' scores, on land that passes both species' rules.
6. Select the highest-scoring sites at least 2 km apart.
7. Share 100 Priority-1 sites among 18 landscape units: each protected area, and each district's forest outside protected areas. Shares are in proportion to each unit's candidate sites, with at least 2 per unit.
8. Test rank stability with 2,000 random weight sets.

The base case keeps sites at least 2 km from mapped settlements. Settlements are built-up areas from GHSL 2020, ESA WorldCover and the forest map, plus 13,825 OpenStreetMap villages and hamlets.

## Results (2 km base case)

| | Tiger | Elephant | Both |
|---|---:|---:|---:|
| Eligible land (km²) | 1,680 | 1,736 | 1,680 |
| Candidate sites | 1,125 | 1,149 | 1,118 |
| Sites inside protected areas | 491 | 479 | 482 |
| Priority-1 score range | 65.2–92.0 | 67.5–89.4 | 61.8–90.7 |
| Priority-1 sites stable in ≥ 80% of weight draws | 67 | 59 | 75 |
| Priority-1 sites passing the land-cover C soil-loss check | 99 | 99 | 99 |

Of the 100 tiger Priority-1 sites:
- 19 are in Similipal, 8 in Satkosia and 5 in the Mahanadi Elephant Reserve;
- 3 are in each of Kotagarh, Sunabeda and Karlapat;
- the remaining 59 are in forest outside protected areas, led by Kandhamal (10), Kalahandi (8) and Kendujhar (7).

Without the shared allocation, all 100 top-scoring sites for each species fall in Similipal.

Share of good habitat (suitability ≥ 0.6) within 2 km of perennial water:

| | Now | With Priority-1 sites | With all base-case sites |
|---|---:|---:|---:|
| Tiger (12,359 km²) | 14.0% | 21.5% | 66.5% |
| Elephant (32,192 km²) | 34.9% | 38.1% | 60.3% |

Settlement buffers matter a great deal. Only 15.7% of the corridor's forest lies 2 km or more from a settlement, and 2.0% lies 5 km or more.

Results tables are in [`outputs/03_results/`](outputs/03_results/) and maps are in [`outputs/04_maps/`](outputs/04_maps/).

## Data

- **Earth Engine:**
  - Copernicus GLO-30 DEM (2024);
  - CHIRPS v2.0 daily rainfall, 1996–2025;
  - OpenLandMap soil;
  - JRC Global Surface Water;
  - MERIT Hydro, used only as a drainage check (median catchment-area ratio 1.02);
  - GHSL 2020 built-up surface;
  - GRIP4 roads;
  - global mining polygons (Maus et al.).
- **Local:**
  - forest-type, canopy-density and NDVI maps from the Satkosia corridor forest mapping (Sentinel-2, 2026);
  - ESA WorldCover 2021;
  - `Satkosia Corridor Plan extent.shp`;
  - `Protected Area-Corridor Plan.shp`.
- **OpenStreetMap:** village and hamlet points (© OpenStreetMap contributors, ODbL).

Large rasters are not included in this repository. The scripts need the local inputs to run.

## Run the workflow

Run the scripts in `scripts/` in numeric order from the project root. The project must sit next to `odisha_forest_maps/` and `SHARED WITH MR MANISH/`.

```bash
export EE_PROJECT="your-project-id"
python scripts/01_download_gee.py
python scripts/02_preprocess.py
python scripts/03_site_model.py      # about 12 GB of RAM
python scripts/04_maps.py
python scripts/05_dynamic_map.py path/to/leaflet.js path/to/leaflet.css
python scripts/06_report.py         # Word and PDF report
```

## Limitations

- No tiger or elephant location records were available for this area. The habitat layers are rule-based. Check them against camera-trap, sign-survey and elephant-movement data before use.
- AHP and habitat weights are expert judgements. Forest Department staff should review them.
- Global road, mine and settlement datasets miss some forest roads, small hamlets and recent mines.
- Perennial water comes from Landsat-based JRC data and WorldCover. Small streams and pools under forest canopy are missed, so the water gap is overstated in dense forest.
- RUSLE values depend strongly on the C-factor method, so use them mainly to compare areas. The DEM is a surface model that includes forest canopy.
- Modelled inflow is not the same as usable storage.
- Treat site coordinates in tiger habitat as sensitive.
