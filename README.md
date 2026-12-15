# Himalayan mammal reassembly: SDM and GDM

R code and environmental inputs for species distribution modeling (SDM) and generalized dissimilarity modeling (GDM) of mammal assemblages in Uttarakhand, western Himalaya.

## Contents

- `SDM_Analysis.R`: species distribution modeling workflow.
- `GDM_Analysis.R`: generalized dissimilarity modeling workflow.
- `Environmental_Layers.zip`: 117 GeoTIFFs for current conditions and two future scenarios.
- `environmental_variables.csv`: predictor descriptions, units, periods, processing, and sources.
- `environmental_file_manifest.csv`: filenames, checksums, coordinate system, grid geometry, and availability.
- `SOURCE_AND_USAGE_NOTES.txt`: environmental data attribution and source terms.

## Environmental inputs

Extract the archive into the input directory to create `environment/current/`, `environment/ssp245_2050/`, and `environment/ssp585_2050/`. Each folder contains 36 plant functional type (PFT) predictors and three terrain predictors: slope, topographic position index, and terrain ruggedness index. PFT predictors summarize 12 cover fractions within 3-, 9-, and 21-km square windows. Current PFTs represent 2015 and future PFTs represent 2050.

The complete predictor set uses 44 layers per scenario. Obtain the four bioclimatic variables (`bio5`, `bio7`, `bio12`, and `bio15`) and elevation directly from WorldClim:

- [Current WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html): 1970–2000, 30 arc-seconds.
- [Future CMIP6 data](https://www.worldclim.org/data/cmip6/cmip6_clim30s.html): MRI-ESM2-0, 2041–2060, SSP245 and SSP585, 30 arc-seconds.
- [WorldClim data-use terms](https://www.worldclim.org/about.html).

Align these inputs to the study grid and mask using the SDM preprocessing workflow and supplied environmental metadata. Check provider scale factors and units before processing. The file manifest records the geometry and checksums of the analysis-ready layers.

## Running the code

The study used R 4.5.0. Package dependencies and version notes are provided in the scripts.

```text
Rscript SDM_Analysis.R INPUT_DIR OUTPUT_DIR prepared
Rscript GDM_Analysis.R INPUT_DIR OUTPUT_DIR
```

Use a separate, empty output directory for each run. Required inputs are checked by each script:

- **SDM prepared mode:** `environment/`, `occurrences.csv`, `background_pool.csv`, and `predictor_selection.csv`.
- **GDM:** `environment/`, `species_master.csv`, `predictor_selection.csv`, `environmental_variables.csv`, and binary SDM prediction stacks in the layout specified in the code.

The repository provides the two analysis scripts and environmental inputs. Supply the additional study inputs listed above when running the workflows.

## Data sources

**PFT:** Chen, G., X. Li, and X. Liu (2022). Global land projection based on plant functional types with a 1-km resolution under socio-climatic scenarios. *Scientific Data* 9:125. [Article](https://doi.org/10.1038/s41597-022-01208-6); [source dataset](https://doi.org/10.5281/zenodo.4584775), CC BY. The study layers were reclassified from 20 source classes into 12 fractions, area-averaged onto the study grid, and summarized within the three moving windows.

**Terrain:** Amatulli et al. (2018). A suite of global, cross-scale topographic variables for environmental and biodiversity modeling. [Article](https://doi.org/10.1038/sdata.2018.40); [source dataset](https://doi.org/10.1594/PANGAEA.867115), CC BY 3.0. The study layers were clipped and aligned to the study grid and held static across scenarios.

Environmental data retain their original attribution and usage terms.
