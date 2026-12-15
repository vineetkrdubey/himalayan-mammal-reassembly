# Himalayan mammal reassembly: SDM and GDM

This repository contains only the two R scripts supplied in the manuscript submission folder and the redistributable environmental layers requested by the author. Prepared on 15 December 2026.

## Files

- `SDM_Analysis.R`: the supplied SDM script, retained byte for byte.
- `GDM_Analysis.R`: the supplied GDM script, retained byte for byte.
- `Environmental_Layers.zip`: 117 GeoTIFFs: 36 plant functional type predictors plus slope, topographic position index, and terrain ruggedness, for each of current, SSP2–4.5, and SSP5–8.5 conditions.
- `environmental_variables.csv`: source descriptions, units, temporal coverage, aggregation, and citations.
- `environmental_file_manifest.csv`: exact filenames, SHA-256 checksums, geometry, CRS, resolution, datatype, missing values, and availability for all 132 expected layers.
- `SOURCE_AND_USAGE_NOTES.txt`: attribution and source terms.

Extract the ZIP into an input folder to create `environment/current`, `environment/ssp245_2050`, and `environment/ssp585_2050`. Each scenario uses 44 predictors. The ZIP provides 39 per scenario; the remaining five are WorldClim-derived inputs described below.

## WorldClim inputs: source downloads

WorldClim prohibits redistribution without prior permission. The author confirmed that redistribution permission has not been obtained. The four climate predictors (`bio5`, `bio7`, `bio12`, `bio15`) and elevation are therefore documented but not copied to this public repository.

- Current WorldClim 2.1, 1970–2000, 30 arc-seconds: https://www.worldclim.org/data/worldclim21.html
- CMIP6 future bioclimate, MRI-ESM2-0, 2041–2060, SSP245 and SSP585, 30 arc-seconds: https://www.worldclim.org/data/cmip6/cmip6_clim30s.html
- Terms: https://www.worldclim.org/about.html

Retrieve the relevant bioclimatic variables and elevation from the provider. Follow the supplied SDM preprocessing code and environmental metadata to align to the study grid and mask. The manifest records the geometry and hashes of the analysis-ready files; obtaining the raw global sources alone does not reproduce those hashes. Preserve the source units: the study metadata specify degrees Celsius for BIO5/BIO7, millimeters for BIO12, and coefficient-of-variation percent for BIO15. Check provider scale factors before reprojection.

## Environmental data attribution

The PFT rasters are study-specific derived products of Chen, G., X. Li, and X. Liu (2022), *Global land projection based on plant functional types with a 1-km resolution under socio-climatic scenarios*, Scientific Data 9:125, https://doi.org/10.1038/s41597-022-01208-6. Source dataset: https://doi.org/10.5281/zenodo.4584775 (CC BY). Source 20-class PFT data were reclassified into 12 fractions, area-averaged onto the study grid, and summarized within 3-, 9-, and 21-km square windows; current PFTs represent 2015 and future PFTs 2050. These files are processed study layers, rather than the original global data.

Slope, TPI, and TRI derive from Amatulli et al. (2018), *A suite of global, cross-scale topographic variables for environmental and biodiversity modeling*, https://doi.org/10.1038/sdata.2018.40. Source data and attribution: https://doi.org/10.1594/PANGAEA.867115 (CC BY 3.0). The supplied layers were clipped/aligned to the study grid and held static across scenarios.

## Running the scripts

The study reports R 4.5.0. Package dependencies and available version notes are declared in the scripts. From a terminal:

```text
Rscript SDM_Analysis.R INPUT_DIR OUTPUT_DIR prepared
Rscript GDM_Analysis.R INPUT_DIR OUTPUT_DIR
```

Use a different, empty output directory for each run. `INPUT_DIR` must contain `environment/` and the other inputs checked by the chosen script. For SDM prepared mode, additional required files include `occurrences.csv`, `background_pool.csv`, and `predictor_selection.csv`. For GDM, they include `species_master.csv`, `predictor_selection.csv`, `environmental_variables.csv`, and the binary SDM prediction stacks in the exact layout checked in the code. Occurrence data, fitted models, SDM prediction stacks, and functional/trophic scripts are outside the author-requested repository scope. This repository alone is therefore not an end-to-end reproduction package.

## Provenance and citation

The two R scripts and included GeoTIFFs were copied without changing their contents. No ecological models were rerun for this deposit. An earlier SDM packaging note in the source project reports an unresolved mismatch between final manuscript Table S2 and archived evaluation files for 30 of 36 taxa. This release does not resolve or independently verify that note; authors should reconcile the final-run provenance before claiming exact reproduction of Table S2.

Repository access: https://github.com/vineetkrdubey/himalayan-mammal-reassembly

A permanent DOI has not yet been assigned to this repository. Link a versioned GitHub release to Zenodo for permanent archiving before final publication. No new blanket license is imposed on the R scripts; environmental source licenses and attribution requirements continue to apply.
