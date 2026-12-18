---
title: "Candidate water-conservation sites for tigers and elephants in the Satkosia Corridor Plan area, Odisha, India"
subtitle: "A multi-criteria GIS assessment"
author: "manishdhasmana49"
date: "December 2026"
---

# Abstract

Dry-season water shapes where tigers (*Panthera tigris*) and Asian elephants (*Elephas maximus*) can live. It also shapes how often they come into conflict with people. We mapped candidate water-conservation sites for both species across the 12 districts of the Satkosia Corridor Plan area in Odisha, India (69,075 km²). The area includes Similipal and Satkosia Tiger Reserves, the Mahanadi Elephant Reserve and the Sunabeda, Kotagarh and Karlapat Wildlife Sanctuaries.

The workflow extends an earlier assessment for the Lemru Elephant Reserve, Chhattisgarh. It combines four parts:

- D8 drainage analysis of the Copernicus GLO-30 DEM;
- SCS curve-number runoff driven by 30 years of CHIRPS daily rainfall;
- RUSLE soil loss;
- rule-based habitat suitability models for each species, built from Sentinel-2 forest-type and canopy-density maps.

Land was excluded if it lay close to settlements, roads, mines, cropland or existing water, or on steep or highly erodible slopes. Remaining drainage lines were scored with species-specific Analytic Hierarchy Process (AHP) weights. Sites were selected at least 2 km apart.

With a 2 km settlement buffer, about 1,680 km² remained eligible. The model found 1,125 candidate sites for tigers, 1,149 for elephants and 1,118 for both species. Ranked by score alone, all 100 top sites for each species fell in Similipal, so 100 Priority-1 sites were shared among 18 landscape units in proportion to their candidate sites.

Adding the tiger Priority-1 sites would raise the share of good tiger habitat within 2 km of perennial water from 14.0% to 21.5%. Adding all base-case sites would raise it to 66.5%. The equivalent figures for elephants are 34.9%, 38.1% and 60.3%.

Settlement distance limits the options more than any other factor. Only 15.7% of the area's forest lies 2 km or more from a settlement, and 2.0% lies 5 km or more. The sites are desk-based candidates for field verification. They are not construction proposals.

# 1. Introduction

Surface water is one of the main resources limiting large mammals in the dry deciduous and moist deciduous forests of eastern India. From February to June, many seasonal streams dry out. Animals then concentrate near the remaining pools, tanks and reservoirs.

For elephants, that concentration often brings herds close to villages and crops, which increases human–elephant conflict. For tigers, the water sources that remain also attract the prey species they depend on. Water sources close to settlements can raise the risk of livestock depredation and retaliatory killing.

Forest departments in India build water-harvesting structures inside protected areas and corridors to spread water more evenly through the dry season. These include saucer ponds, earthen ponds, percolation tanks and check dams. Where to build them is often decided case by case. A spatially explicit, repeatable method helps to put them where they are hydrologically feasible, ecologically useful and away from people.

An earlier study developed such a method for elephants in the Lemru Elephant Reserve, Chhattisgarh. This report applies the same method to the Satkosia Corridor Plan area in Odisha, with three changes:

1. it models tiger and elephant needs separately;
2. it identifies sites that serve both species;
3. it shares priorities among the protected areas and districts of a large, multi-district landscape.

# 2. Study area

The study area is the 12 districts in the Satkosia Corridor Plan extent: Anugul, Balangir, Baudh, Cuttack, Dhenkanal, Kalahandi, Kandhamal, Kendujhar, Mayurbhanj, Nayagarh, Nuapada and Subarnapur. Together they cover 69,075 km² of central and northern Odisha (Figure 1).

About 32,150 km² (47%) is forest with at least 10% canopy cover. The rest is mainly agriculture, grassland and settlements. Mean annual rainfall (1996–2025) ranges from 1,243 to 1,851 mm, with a mean of 1,502 mm. Most of it falls in the June–September monsoon.

The protected areas inside the study area are:

- Similipal Tiger Reserve: 918 km² core and 1,437 km² buffer;
- Satkosia Tiger Reserve: 553 km² core and 673 km² buffer;
- the part of the Mahanadi Elephant Reserve inside the 12 districts: 959 km²;
- Sunabeda Wildlife Sanctuary: 625 km²;
- Kotagarh Wildlife Sanctuary: 461 km²;
- Karlapat Wildlife Sanctuary: 147 km².

![Figure 1. Protected areas and districts of the Satkosia Corridor Plan area.](../outputs/04_maps/17_protection.png){width=95%}

The forests are mainly Sal (*Shorea robusta*) and mixed deciduous types, following Champion and Seth (1968) (Figure 2). Moist low-level Sal, moist and dry mixed deciduous forest and high-level Sal cover most of the forested hills.

![Figure 2. Forest types mapped from Sentinel-2 imagery (2026) and Forest Department division statistics.](../outputs/04_maps/15_forest_type.png){width=95%}

# 3. Data

All layers were aligned to one 40 m grid in an Albers equal-area projection, so that areas are exact (Table 1). This is the grid of the corridor forest-type and canopy-density maps.

Table: Table 1. Data sources.

| Theme | Dataset | Use |
|------|------------|---------|
| Elevation | Copernicus GLO-30 DEM (2024 release) | Slope, flow routing, catchments, wetness index |
| Rainfall | CHIRPS v2.0 daily, 1996–2025 (Funk et al., 2015) | Annual and seasonal rainfall, runoff ratios, RUSLE R |
| Soil | OpenLandMap sand, clay and organic carbon (0 cm) | Hydrologic soil group, RUSLE K, water retention |
| Forest | Satkosia corridor forest-type, canopy-density and NDVI maps (Sentinel-2, 2026) | Habitat suitability, eligible land, RUSLE C |
| Land cover | ESA WorldCover 2021 (Zanaga et al., 2022) | Curve numbers, cropland, built-up area, water |
| Surface water | JRC Global Surface Water v1.4 (Pekel et al., 2016) | Perennial and seasonal water |
| Settlements | GHSL 2020 built-up surface; OpenStreetMap villages and hamlets (13,825 points) | Settlement distance |
| Roads | GRIP4 global roads (Meijer et al., 2018) | Road distance |
| Mines | Global mining polygons (Maus et al., 2022) | Mine distance |
| Protected areas | Protected Area-Corridor Plan boundaries | Protection status, reporting units |
| Drainage check | MERIT Hydro (Yamazaki et al., 2019) | Independent check of catchment areas |

# 4. Methods

## 4.1 Terrain and drainage

The DEM was smoothed with a one-cell Gaussian filter to reduce canopy and radar noise. Depressions were filled with the priority-flood algorithm (Barnes et al., 2014). Flow was routed with the D8 method (O'Callaghan and Mark, 1984). From this we derived:

- upstream contributing area;
- Strahler (1957) stream order for channels draining at least 5 ha;
- the topographic wetness index (Beven and Kirkby, 1979).

To check the drainage, we compared the modelled upstream areas with MERIT Hydro at 1.63 million channel cells with 1–10 km² catchments. The median ratio was 1.02, and 80% of cells agreed within a factor of two.

## 4.2 Runoff and soil loss

Annual surface runoff was estimated with the SCS curve-number method (USDA SCS, 1986). Curve numbers were assigned from WorldCover classes and hydrologic soil groups. Each curve number was converted to a runoff ratio by applying the SCS-CN equation to the 30-year daily rainfall series for the study area.

Soil loss was estimated with RUSLE using these factors:

- **R:** rainfall erosivity from annual rainfall (Renard and Freimund, 1994);
- **K:** soil erodibility from the EPIC equation (Sharpley and Williams, 1990);
- **LS:** slope length and steepness from flow accumulation, with slope length capped at 300 m (Moore and Burch, 1986);
- **C:** cover management from February–March NDVI (van der Knijff et al., 2000);
- **P:** contour-farming factors on cropland (Wischmeier and Smith, 1978).

The NDVI-based C factor is known to be high under deciduous canopy. We therefore also computed soil loss with a land-cover lookup C factor, as a check. Both runoff and soil loss were averaged over each cell's upstream catchment along the D8 network.

## 4.3 Habitat suitability

No tiger or elephant location records were available for the whole area. Habitat suitability was therefore modelled with transparent, rule-based weighted overlays on a 0–1 scale (Table 2). The factors reflect well-established habitat needs:

- **Tigers** need large blocks of dense forest away from people, roads and other disturbance, ideally under legal protection.
- **Elephants** prefer Sal, moist mixed deciduous forest and bamboo on gentle terrain, within connected forest.

Settlements, perennial water and built-up land were set to zero.

Table: Table 2. Habitat suitability factors and weights.

| Factor | Tiger | Elephant |
|--------------|---:|---:|
| Forest type preference | 15% | 25% |
| Canopy density preference | 20% | 10% |
| Forest core area (share of forest within 5 km) | 20% | – |
| Forest connectivity (share of forest within 3 km) | – | 15% |
| Settlement distance | 15% | 10% |
| Road distance (all roads for tiger, major roads for elephant) | 10% | 5% |
| Protection status | 15% | 15% |
| Terrain (rugged-terrain penalty for tiger, gentle terrain for elephant) | 5% | 15% |
| Elevation | – | 5% |

## 4.4 Exclusion rules

A cell was eligible for a water structure only if it met every rule below (Table 3). Two rules apply to one species only:

- **Tiger:** forest canopy of at least 10%, and at least 40% forest within 5 km, so that sites stay inside large forest blocks.
- **Elephant:** at least 30% forest within 3 km, so that new water does not draw herds into farmland.

"Both" sites had to pass both sets of rules.

Settlements combined three sources: built-up patches of at least 0.5 ha from GHSL, WorldCover and the forest map; and OpenStreetMap village and hamlet points. The settlement buffer was tested at 1–5 km, with 2 km as the base case.

Candidate sites also had to lie on a drainage line with a catchment of 5–1,000 ha.

Table: Table 3. Exclusion rules.

| Rule | Limit |
|------|---------|
| Settlement distance | ≥ 1–5 km (base case 2 km) |
| Slope | ≤ 11.3° (20%) |
| Existing water | Not on, or within 60 m of, mapped water |
| Land cover | Natural forest, scrub or grassland |
| Mines | ≥ 1 km |
| Roads | ≥ 300 m from major roads; ≥ 100 m from minor roads |
| Catchment soil loss | ≤ 40 t ha⁻¹ yr⁻¹ |

## 4.5 Site scoring

Eligible drainage cells were scored with the Analytic Hierarchy Process (Saaty, 1980). Criteria fell into four groups: water availability, species need and use, terrain and erosion, and human disturbance.

Water availability and terrain criteria were the same for both species. The two models differ in three ways:

1. **Need and use criteria:**
   - the tiger model uses habitat suitability, distance to perennial water (the water gap), dry-season NDVI as a proxy for prey forage, and canopy shade;
   - the elephant model uses habitat suitability, water gap, forest-type preference, dry-season forage and forest connectivity.
2. **Disturbance weighting:** the tiger model weights human disturbance as highly as water availability and need. The elephant model weights cropland distance highest within the disturbance group, to reduce crop raiding.
3. **Water-gap scale:** tiger water gaps score from 0.5 to 2.5 km, and elephant water gaps from 1 to 4 km, reflecting the elephant's larger daily range.

All AHP consistency ratios were below 0.02, well under the accepted limit of 0.10. Table 4 lists the ten heaviest criteria for each species. The "both" score is the geometric mean of the tiger and elephant scores, so a site must score well for both species to rank highly.

Table: Table 4. Ten heaviest AHP criteria (share of total weight).

| Tiger | Weight | Elephant | Weight |
|---------|---:|---------|---:|
| Catchment runoff | 12.0% | Catchment runoff | 14.0% |
| Settlement distance | 11.5% | Elephant habitat suitability | 9.9% |
| Tiger habitat suitability | 10.0% | Water gap | 9.9% |
| Water gap | 10.0% | Catchment soil loss | 9.0% |
| Catchment soil loss | 7.7% | Catchment size | 8.8% |
| Catchment size | 7.5% | Cropland distance | 6.7% |
| Road distance | 7.0% | Soil water retention (clay) | 5.3% |
| Prey forage (dry-season NDVI) | 5.4% | Forest type preference | 5.3% |
| Soil water retention (clay) | 4.6% | Dry-season forage (NDVI) | 5.3% |
| Slope | 4.2% | Slope | 4.9% |

## 4.6 Site selection and priorities

Eligible drainage cells were taken in order of score. A cell was accepted as a site only if it lay at least 2 km from every site already chosen. Each site was assigned a structure type:

- **Water hole or saucer pond:** catchment below 25 ha.
- **Percolation tank or earthen pond:** catchment of 25–200 ha on slopes of 5° or less, or a larger catchment on a first-order stream.
- **Check dam or stop dam:** larger catchments on streams of order 2 or more.

Estimated annual inflow is catchment area multiplied by catchment runoff.

Ranked by score alone, all 100 top sites for each species fell in Similipal Tiger Reserve. Similipal is the largest and most remote forest block, with high rainfall. For a corridor plan, we instead shared 100 Priority-1 sites among 18 landscape units: each protected area, and each district's forest outside protected areas. Each unit received a share in proportion to its number of candidate sites, with at least 2 per unit. Within each unit, the highest-scoring sites were chosen. Priority 2 shared the next 100 sites the same way.

## 4.7 Sensitivity and expected benefit

We tested how sensitive the rankings were to the weights. We drew 2,000 random weight sets from a Dirichlet distribution centred on the AHP weights, with a concentration of 60. A site's stability is the share of draws in which it stayed within its unit's Priority-1 quota.

To estimate the expected benefit, we measured how much good habitat (suitability ≥ 0.6) lies within 1, 2 and 3 km of perennial water. We did this before and after adding the selected sites.

# 5. Results

## 5.1 Hydrology and erosion

Mean annual runoff was 85 mm, a mean runoff ratio of 5.6%. Runoff was highest on clay-rich soils, cropland and built-up land, and lowest under dense forest (Figure 3).

With the NDVI-based C factor, mean modelled soil loss was 47.5 t ha⁻¹ yr⁻¹, and 26% of the area exceeded 40 t ha⁻¹ yr⁻¹. With the land-cover C factor, the mean was 8.9 t ha⁻¹ yr⁻¹. The absolute values therefore depend strongly on the C-factor method and are best used to compare areas.

Perennial water covered 1,026 km², mostly in reservoirs and the larger rivers.

![Figure 3. Mean annual surface runoff (SCS-CN).](../outputs/04_maps/08_runoff.png){width=95%}

## 5.2 Habitat suitability

Good tiger habitat (suitability ≥ 0.6) covered 12,359 km². It was concentrated in Similipal, Satkosia and the Kotagarh–Kandhamal–Kalahandi forest belt (Figure 4).

Good elephant habitat covered 32,192 km² and was more widespread (Figure 5). Elephants are less sensitive to people, prefer moderately dense rather than very dense forest, and use more of the landscape.

![Figure 4. Tiger habitat suitability (rule-based).](../outputs/04_maps/18_tiger_habitat.png){width=95%}

![Figure 5. Elephant habitat suitability (rule-based).](../outputs/04_maps/19_elephant_habitat.png){width=95%}

## 5.3 Eligible land and settlement buffers

Natural vegetation, slope and soil-loss limits together left about 15,085 km². The species forest-block rules reduced this to 9,722 km² for tigers and 11,973 km² for elephants.

Settlement distance was the strongest constraint (Table 5, Figure 9). With a 2 km buffer, eligible land fell to 1,680 km² for tigers and 1,736 km² for elephants, of which about 155 km² lay on suitable drainage lines.

Raising the buffer to 5 km left only about 355 km² eligible. All remaining sites were then in four districts, and 120 of the 129 tiger sites were in Similipal. With buffers of 1–3 km, every district still had sites.

Table: Table 5. Effect of the settlement buffer.

| Buffer | Tiger: eligible land (km²) | Tiger: sites | Elephant: eligible land (km²) | Elephant: sites | Both: sites |
|--|---:|--:|---:|--:|--:|
| 1 km | 4,462 | 3,101 | 4,852 | 3,402 | 3,095 |
| 2 km | 1,680 | 1,125 | 1,736 | 1,149 | 1,118 |
| 3 km | 840 | 472 | 856 | 460 | 466 |
| 4 km | 517 | 220 | 519 | 224 | 217 |
| 5 km | 355 | 129 | 355 | 128 | 128 |

## 5.4 Candidate sites

In the 2 km base case, 491 tiger sites, 479 elephant sites and 482 "both" sites lay inside protected areas (Figures 6–8). The species lists overlap only partly: 48 of the 100 tiger Priority-1 sites lie within 300 m of an elephant Priority-1 site.

Priority-1 sites (Table 6) had these median characteristics (tiger list):

| Characteristic | Median |
|------|---:|
| Slope | 2.4° |
| Catchment | 50 ha |
| Distance to nearest settlement | 3.5 km |
| Distance to perennial water | 6.2 km |
| Canopy cover | 82% |

Most lay in moist low-level Sal forest (69 of 100). About 85% of Priority-1 sites suit percolation tanks or earthen ponds, 9–13% suit water holes and 2–6% suit check dams. Together the 100 tiger Priority-1 sites would capture an estimated 1.2 million m³ of runoff a year, and the elephant sites 1.3 million m³.

Table: Table 6. Priority-1 sites by landscape unit (2 km buffer).

| Landscape unit | Candidate sites (tiger) | Tiger | Elephant | Both |
|-----------|----:|--:|---:|--:|
| Similipal Tiger Reserve | 286 | 19 | 18 | 18 |
| Satkosia Tiger Reserve | 106 | 8 | 8 | 8 |
| Mahanadi Elephant Reserve | 50 | 5 | 5 | 5 |
| Kotagarh WLS | 19 | 3 | 3 | 3 |
| Sunabeda WLS | 16 | 3 | 3 | 3 |
| Karlapat WLS | 14 | 3 | 3 | 3 |
| Kandhamal, outside PAs | 140 | 10 | 10 | 10 |
| Kalahandi, outside PAs | 105 | 8 | 8 | 8 |
| Kendujhar, outside PAs | 89 | 7 | 7 | 7 |
| Nayagarh, outside PAs | 69 | 6 | 6 | 6 |
| Anugul, outside PAs | 61 | 5 | 6 | 5 |
| Balangir, outside PAs | 41 | 4 | 4 | 4 |
| Baudh, outside PAs | 38 | 4 | 4 | 4 |
| Dhenkanal, outside PAs | 34 | 4 | 4 | 4 |
| Cuttack, outside PAs | 20 | 3 | 3 | 3 |
| Nuapada, outside PAs | 14 | 3 | 3 | 3 |
| Subarnapur, outside PAs | 14 | 3 | 3 | 3 |
| Mayurbhanj, outside PAs | 9 | 2 | 2 | 3 |
| **Total** | **1,125** | **100** | **100** | **100** |

![Figure 6. Candidate sites for tigers. Priority-1 sites are coloured by structure type; other candidates are grey.](../outputs/04_maps/23_final_sites_tiger.png){width=95%}

![Figure 7. Candidate sites for elephants.](../outputs/04_maps/24_final_sites_elephant.png){width=95%}

![Figure 8. Candidate sites for both species.](../outputs/04_maps/25_final_sites_both.png){width=95%}

## 5.5 Robustness

Priority-1 rankings were largely stable when the weights were varied. The median Priority-1 site stayed inside its unit's quota in:

- 95% of weight draws for tigers;
- 90% for elephants;
- 99% for both species.

The number of Priority-1 sites stable in at least 80% of draws was 67 for tigers, 59 for elephants and 75 for both. Only 1 of 100 Priority-1 sites per list failed the catchment soil-loss limit when the land-cover C factor replaced the NDVI-based C factor.

## 5.6 Expected change in water access

Perennial water is scarce in the best tiger habitat (Table 7). These areas are mostly remote, forested hills, and existing water is concentrated in valleys and reservoirs.

- **Priority-1 sites** would raise the share of good tiger habitat within 2 km of water from 14.0% to 21.5%.
- **All base-case candidate sites** would raise it to 66.5%.
- **Elephants** gain less from Priority 1 alone (34.9% to 38.1%), because their good habitat is already closer to water. Building all base-case sites would raise the elephant figure to 60.3%.

Table: Table 7. Share of good habitat (suitability ≥ 0.6) within a given distance of perennial water.

| Species | Distance | Now | With Priority-1 sites | With all base-case sites |
|----|---|---|-----:|-----:|
| Tiger | 1 km | 4.0% | 6.4% | 27.6% |
| Tiger | 2 km | 14.0% | 21.5% | 66.5% |
| Tiger | 3 km | 27.3% | 38.9% | 83.5% |
| Elephant | 1 km | 14.0% | 15.0% | 24.7% |
| Elephant | 2 km | 34.9% | 38.1% | 60.3% |
| Elephant | 3 km | 51.2% | 56.5% | 79.9% |

![Figure 9. Number of candidate sites and eligible land under different settlement buffers.](../outputs/04_maps/26_scenario_comparison.png){width=85%}

# 6. Discussion

The assessment shows that water-conservation sites for tigers and elephants in this corridor are limited more by people than by hydrology. Suitable drainage lines with enough runoff are common. However, fewer than one in six forest cells lie 2 km or more from a settlement, and at 5 km almost all remaining land is in Similipal. A 2 km buffer, as used for Lemru, keeps options in every district. Larger buffers would be justified mainly inside tiger reserve cores.

The two species overlap substantially, but not completely. Tiger sites favour dense, remote forest blocks with shade and protection. Elephant sites extend into more open Sal and mixed forest, while still avoiding cropland. Sites that score well for both species are an efficient first investment. Elephant-only sites near forest edges need extra care, because new water there could draw herds towards crops.

The landscape-unit allocation is a planning choice, not an ecological result. It prevents the largest block from taking every priority slot. It also spreads investment across the corridor's sanctuaries and the forests that connect them. Managers who prefer a pure ranking, or a different split, can re-rank the published site tables directly.

The results depend on several assumptions:

- **Habitat models:** no species records were available, so the habitat models are rule-based. They should be validated with camera-trap, sign-survey and elephant-movement data, and adjusted where needed.
- **Disturbance data:** global settlement, road and mine datasets miss some forest roads, small hamlets and recent mines.
- **Existing water:** perennial water comes from Landsat-based and 10 m land-cover products. These miss small streams and pools under forest canopy, so the water gap in dense forest is overstated.
- **Soil loss:** RUSLE values vary several-fold with the C-factor method.
- **Elevation:** the DEM is a surface model that includes canopy height.
- **Inflow:** modelled inflow is not the same as usable storage, which depends on site geometry, seepage and evaporation.

# 7. Recommendations

1. Field-verify Priority-1 sites first, starting with the "both species" list and with sites that were stable in at least 80% of weight draws. At each site, check:
   - soil and seepage;
   - the bed and bank profile;
   - land status;
   - signs of animal use.
2. Prefer saucer ponds and earthen ponds with gentle, ramped banks, which suit both species. Use check dams only where the stream order and the bed support them.
3. Inside tiger reserve cores, consider a larger settlement buffer (3–5 km). Outside protected areas, review elephant sites near forest edges with local staff to avoid drawing herds towards crops.
4. Validate and refine the habitat models with existing monitoring data, then rerun the workflow. The scripts are open and take minutes to rerun once the inputs are prepared.
5. Treat site coordinates in tiger habitat as sensitive when sharing results outside the Forest Department.

# Data and code availability

Code, site tables (CSV), maps and an interactive web map are available at https://github.com/manishdhasmana49/satkosia-water-sites. The web map is at https://manishdhasmana49.github.io/satkosia-water-sites/. Input rasters are not redistributed. The Earth Engine datasets can be downloaded with the included scripts.

# References

Barnes, R., Lehman, C. and Mulla, D. (2014). Priority-flood: an optimal depression-filling and watershed-labeling algorithm for digital elevation models. *Computers & Geosciences*, 62, 117–127.

Beven, K. J. and Kirkby, M. J. (1979). A physically based, variable contributing area model of basin hydrology. *Hydrological Sciences Bulletin*, 24(1), 43–69.

Champion, H. G. and Seth, S. K. (1968). *A Revised Survey of the Forest Types of India*. Manager of Publications, Government of India, Delhi.

Funk, C. et al. (2015). The climate hazards infrared precipitation with stations — a new environmental record for monitoring extremes. *Scientific Data*, 2, 150066.

Maus, V. et al. (2022). An update on global mining land use. *Scientific Data*, 9, 433.

Meijer, J. R., Huijbregts, M. A. J., Schotten, K. C. G. J. and Schipper, A. M. (2018). Global patterns of current and future road infrastructure. *Environmental Research Letters*, 13, 064006.

Moore, I. D. and Burch, G. J. (1986). Physical basis of the length-slope factor in the Universal Soil Loss Equation. *Soil Science Society of America Journal*, 50, 1294–1298.

O'Callaghan, J. F. and Mark, D. M. (1984). The extraction of drainage networks from digital elevation data. *Computer Vision, Graphics, and Image Processing*, 28, 323–344.

Pekel, J.-F., Cottam, A., Gorelick, N. and Belward, A. S. (2016). High-resolution mapping of global surface water and its long-term changes. *Nature*, 540, 418–422.

Renard, K. G. and Freimund, J. R. (1994). Using monthly precipitation data to estimate the R-factor in the revised USLE. *Journal of Hydrology*, 157, 287–306.

Saaty, T. L. (1980). *The Analytic Hierarchy Process*. McGraw-Hill, New York.

Sharpley, A. N. and Williams, J. R. (eds.) (1990). *EPIC — Erosion/Productivity Impact Calculator: 1. Model Documentation*. USDA Technical Bulletin 1768.

Strahler, A. N. (1957). Quantitative analysis of watershed geomorphology. *Transactions, American Geophysical Union*, 38(6), 913–920.

USDA Soil Conservation Service (1986). *Urban Hydrology for Small Watersheds*. Technical Release 55.

van der Knijff, J. M., Jones, R. J. A. and Montanarella, L. (2000). *Soil Erosion Risk Assessment in Europe*. EUR 19044 EN, European Soil Bureau.

Wischmeier, W. H. and Smith, D. D. (1978). *Predicting Rainfall Erosion Losses: A Guide to Conservation Planning*. Agriculture Handbook 537, USDA.

Yamazaki, D. et al. (2019). MERIT Hydro: a high-resolution global hydrography map based on latest topography dataset. *Water Resources Research*, 55, 5053–5073.

Zanaga, D. et al. (2022). *ESA WorldCover 10 m 2021 v200*. Zenodo. https://doi.org/10.5281/zenodo.7254221
