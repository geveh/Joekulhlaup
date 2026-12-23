# Joekulhlaup

Code for the study "Rise and decline of jökulhlaups driven by ice-dam retreat" (Veh, Lützow, Luna & Korup). The R scripts estimate trends in pre-jökulhlaup lake area and jökulhlaup frequency at 125 ice-dammed lakes, derive the lake-specific annual probability of a large jökulhlaup, relate lake-area change to ice-dam retreat, and draw all figures, Extended Data figures and Supplementary figures of the paper.

## Software

The analysis was run in R version 4.5.2 (2025-10-31 ucrt) on Windows. The packages are loaded at the top of `00_config.R` and of each script; the Bayesian models use **brms** with the Stan backend. Steps 2 and 3 fit several thousand Stan models and run in parallel (`N_WORKERS` in `00_config.R`); all other scripts run within minutes.

## Data

All input data are archived on Zenodo (https://doi.org/10.5281/zenodo.25570479). Download the archive and unzip it next to the scripts; it contains the two folders `data_input` (input data) and `output` (manual classifications and model results, in the places where the scripts expect them). Two public datasets are not part of the archive and must be downloaded separately into `data_input` (see below). Set the working directory to the script folder before running any script; all outputs are written to `output/`.

`data_input` and `output` contain:

| File or folder | Content |
|---|---|
| `glofdatabase_2026_02_23.ods` | GLOF database V4.2, frozen on 28 July 2026 |
| `GLOF_data/RGI60_*/` | Mapped lake outlines before (`*BEF.gpkg`) and after (`*AFT.gpkg`) each jökulhlaup |
| `GLOF_data/Centerlines/Transects_smooth.gpkg` | Lake centrelines used to track the ice front and the upstream lake end |
| `filtered_data_SF.RDS`, `available_satellite images.RDS` | Mapped jökulhlaups and annual satellite image availability per lake |
| `dam_fronts_positions/*_repro_v.gpkg` | ITS_LIVE ice velocities sampled downstream of the ice front |
| `wgms-amce-2026-02-10/glacier/` | Annual glacier mass changes (not included, see below) |
| `RGI2000-v7.0-G-global/` | Glacier outlines for the maps of Figure 2 (not included, see below) |
| `figures_input/LakeNoLake_Tulsequah.png` | Photograph in Figure 2g |
| `output/lake_intersections/*.gpkg` | Areas gained and lost per trend segment, classified by hand (see below) |
| `output/data/sources_marked.csv` | Sources of each jökulhlaup, classified by hand (step 10) |
| `output/results/` | Main model results, incl. the logistic and Poisson models of steps 13 and 21 |

External data not included in the archive:

- Glacier outlines: RGI 7.0 Consortium (2023). Randolph Glacier Inventory — A Dataset of Global Glacier Outlines, Version 7.0. Boulder, Colorado USA. NSIDC: National Snow and Ice Data Center. https://doi.org/10.5067/f6jmovy5navz
- Annual glacier mass changes: WGMS (2026). Annual mass-change estimates for the world's glaciers (version 2026-02-10). https://doi.org/10.5904/wgms-amce-2026-02-10. Related publication: Dussaillant, I., Hugonnet, R., Huss, M., Berthier, E., Bannwart, J., Paul, F., and Zemp, M. (2025). Annual mass change of the world's glaciers from 1976 to 2024 by temporal downscaling of satellite data with in-situ observations. Earth System Science Data, 17(5), 1977–2006. https://essd.copernicus.org/articles/17/1977/2025/

The fitted models are not archived because of their size; they are recreated by steps 2 and 3. These results are included in the archive, so that the main and Extended Data figures can be redrawn without refitting. Supplementary Figures 1 and 3 show every fitted model and need steps 2 and 3.

## Order of the scripts

`00_config.R` (paths, sampling settings, sample definition, figure style) and `helpers.R` (functions shared by the model scripts) are sourced by all other scripts.

| Step | Script | Content | Paper |
|---|---|---|---|
| 1 | `01_prepare_data.R` | Reads the GLOF database, assigns every candidate lake its status, computes lake areas, perimeters and mapping uncertainties | Suppl. Table 3 |
| 2 | `02_fit_area.R` | Six lake-area models per lake, with measurement error and leave-one-out cross-validation | |
| 3 | `03_fit_counts.R` | Two zero-inflated Poisson models of annual jökulhlaup counts per lake | |
| 4 | `04_select_hazard.R` | Model selection, trend classes, shape probabilities, jökulhlaup rates, hazard for all thresholds and scenarios | Suppl. Tables 1, 2, 4 |
| 5 | `04b_fit_prior_sensitivity.R` | Refits the selected models with half and double prior widths; run step 4 again afterwards | Suppl. Table 2 |
| 6 | `05_dependence.R` | Jökulhlaup size versus refilling interval within lakes, since 2016 | |
| 7 | `06_area_volume.R` | Lake area as a predictor of flood volume and peak discharge | ED Fig. 1 |
| 8a | `07a_ice_front.R` | Positions and migration rates of the ice front and the upstream lake end | |
| 8b | `07b_velocity_mass_balance.R` | Ice velocity at the dam and glacier mass balance per trend segment | |
| 8c | `07c_migration.R` | Regression of lake-area change on migration, velocity and mass balance | |
| 8d | `07d_lake_intersections.R` | Writes areas gained and lost per trend segment for classification by hand | |
| 8e | `07e_gain_loss.R` | Area gains at the ice front versus losses upstream | Fig. 3a–e |
| 9 | `08_partial_drainage.R` | Remaining lake area after drainage | Suppl. Fig. 7 |
| 10 | `09_data_sources.R` | Satellite and documentary sources per lake (two steps, sources are classified by hand in between) | |
| 11 | `11_candidate_lakes.R` | Analysed versus other candidate lakes | Suppl. Fig. 8, Suppl. Table 3 |
| 12 | `12_figure2.R` | Figure 2 | Fig. 2 |
| 13 | `13_ed_image_availability.R` | Satellite image availability and jökulhlaup reporting | ED Fig. 8 |
| 14 | `14_figure3g.R`, `15_figure3f.R`, `16_figure3.R` | Panels f and g and assembly of Figure 3 | Fig. 3 |
| 15 | `17_figure4.R` | Figure 4 | Fig. 4 |
| 16 | `18_figure5.R` | Figure 5 | Fig. 5 |
| 17 | `19_ed_front_vs_back.R` | Migration of the ice front versus the upstream lake end | ED Fig. 2 |
| 18 | `20_ed_migration_regression.R` | Lake-area change versus migration | ED Fig. 4 |
| 19 | `21_ed_velocity_by_lake.R` | Ice velocity during lake growth and shrinkage | ED Fig. 5 |
| 20 | `22_ed_zero_inflation.R` | Zero-inflation probability | ED Fig. 6 |
| 21 | `23_ed_image_massloss.R` | Effects of image availability and glacier mass loss per lake | ED Fig. 7 |
| 22 | `24_ed_dependence.R` | Jökulhlaup size and refilling interval | ED Fig. 9 |
| 23 | `25_suppl_area_models.R` | Lake-area models of every lake | Suppl. Fig. 1 |
| 24 | `26_suppl_profiles.R` | Ice-front and upstream-end positions of every lake (needs internet for the basemap) | Suppl. Fig. 2 |
| 25 | `27_suppl_count_hazard.R` | Jökulhlaup-rate models and hazard of every lake | Suppl. Fig. 3 |
| 26 | `28_suppl_image_curves.R` | Image availability and reporting probability per lake | Suppl. Fig. 4 |
| 27 | `29_suppl_massloss_curves.R` | Glacier mass loss and jökulhlaup counts per lake | Suppl. Fig. 5 |
| 28 | `30_suppl_perimeter_area.R` | Perimeter versus area of the mapped outlines | Suppl. Fig. 9 |

Supplementary Figure 6 (satellite images of crevasses and icebergs) was not produced with R. `fig2_map_labels.csv` holds the positions of the place names in Figure 2, and `fig3d_sketch.svg` is the sketch in Figure 3d.

Each script states its inputs and outputs in its header. Fits are cached: a model is only refitted when its data, priors or sampling settings change.

## Manual steps

1. **ITS_LIVE velocities (between steps 8a and 8b).** Step 8a writes points downstream of the ice front. Their velocities were sampled in QGIS from the ITS_LIVE annual mosaics (v2.1, 120 m) and saved as `data_input/dam_fronts_positions/<region>_repro_v.gpkg`. These files are part of the data archive.
2. **Gain and loss classification (between steps 8d and 8e).** The column `loss` in `output/lake_intersections/*.gpkg` was filled by hand (`g` = gain at the ice front, `l` = loss by lake-level lowering). The classified files are part of the data archive.
3. **Data sources (step 10).** `output/data/sources_marked.csv` was classified by hand and is part of the data archive.

## Citation

Veh, G., Lützow, N., Luna, L. V. & Korup, O. Rise and decline of jökulhlaups driven by ice-dam retreat. *Nature Geoscience* (in review).

## Licence

GNU General Public License v3.0 (see `LICENSE`).

## Contact

Georg Veh, University of Potsdam, georg.veh@uni-potsdam.de
