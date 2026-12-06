# Bycatch Mapping Using Geostatistical and Spatial Analysis in R

## Overview

This repository contains R-based analytical workflows for the spatial and temporal assessment of bycatch distribution from mid-water trawl fisheries. It applies geostatistical and spatial analysis techniques to examine the distribution, spatial variability, and potential concentration areas of commercially important and non-target fish species.

The workflows use spatially referenced fisheries data to generate distribution maps, assess spatial autocorrelation, model spatial continuity, and identify patterns in bycatch distribution across different fishing seasons.

## Objectives

- Analyse the spatial distribution and variability of bycatch species in mid-water trawl fisheries.
- Identify spatial patterns and potential areas of high bycatch concentration.
- Examine spatial autocorrelation and spatial continuity using variogram analysis.
- Generate spatial prediction maps using kriging interpolation.
- Investigate spatial and temporal variability using Empirical Orthogonal Function (EOF) analysis.

## Analytical Methods

### 1. Spatial Data Preparation and Exploration
- Import and organise spatially referenced fisheries data.
- Prepare longitude, latitude, and catch-related variables for spatial analysis.
- Conduct exploratory statistical analysis and data visualisation.
- Examine seasonal datasets and prepare spatial data for geostatistical modelling.

### 2. Variogram Analysis
- Construct empirical variograms to examine spatial autocorrelation.
- Assess spatial dependence and continuity in fisheries observations.
- Fit theoretical variogram models to describe spatial structures.
- Examine spatial variation across different datasets and seasons.

### 3. Kriging and Spatial Prediction
- Develop geostatistical models using fitted variogram structures.
- Apply kriging interpolation to estimate fish distribution at unsampled locations.
- Generate spatial prediction surfaces and contour maps.
- Visualise kriging variance and associated spatial prediction uncertainty.

### 4. Empirical Orthogonal Function (EOF) Analysis
- Convert spatial prediction layers into raster-based data matrices.
- Apply singular value decomposition (SVD) to examine dominant spatial patterns.
- Derive spatial EOFs and corresponding temporal principal component series.
- Visualise the dominant modes of spatial variability.

## Repository Structure

| File / Folder | Description |
|---|---|
| `Grid_autocorrelation1.R` | Main R script covering spatial data preparation, variogram analysis, kriging, spatial prediction and EOF analysis. |
| `Variogram model_mapping` | R script containing variogram modelling and spatial mapping workflows. |
| `Rgeostat_demo.R` | Demonstration scripts based on geostatistical methods for fisheries and marine ecological applications. |
| `Coast and depth contours/` | Supporting spatial information and mapping resources. |
| `Prediction_monsoon1.jpg` | Example spatial prediction output. |
| `tumbil_eof1.jpg` | Example EOF-based spatial visualisation. |
| `Grid_autocorrelation.Rproj` | RStudio project file. |

## Software and R Packages

The analytical workflows use R and geospatial/statistical packages, including:

- `geoR`
- `RGeostats`
- `rgeos`
- `spacetime`
- `raster`
- `maps`
- `mapdata`
- `dplyr`
- `tidyr`
- `MASS`
- `Hmisc`
- `fields`
- `fBasics`
- `plot3D`
- `viridis`

Additional packages may be required depending on the specific script and analysis being performed.

## Data Requirements

The workflows use spatially referenced fisheries data containing geographic coordinates and catch-related observations.

The main script refers to seasonal datasets such as:

- `Grid_monsoon.csv`
- `Grid_winter.csv`
- `Grid_summer.csv`

Additional spatial boundary and supporting files are required for some mapping procedures. The input data should contain appropriately formatted longitude, latitude, and species-specific catch or abundance information.

**Note:** The original input datasets may not be included in this repository. Users should provide their own datasets and update the file paths and variable names according to their data structure.

## How to Use

1. Clone or download this repository.
2. Open the RStudio project or individual R scripts.
3. Install the required R packages.
4. Place the required fisheries datasets and supporting spatial files in the appropriate project directories.
5. Update the input file paths, variable names, and spatial boundaries as required.
6. Execute the scripts sequentially to perform the spatial analysis and generate outputs.

## Applications

The analytical workflows can support:

- Spatial assessment of bycatch distribution in trawl fisheries.
- Identification of potential bycatch concentration areas.
- Understanding seasonal changes in spatial distribution.
- Geostatistical mapping of fisheries resources.
- Spatially informed fisheries monitoring and management.

## License

This repository is distributed under the MIT License. Refer to the `LICENSE` file for details.

## Author

**Dr. Abdul Azeez P.**
ICAR-Central Marine Fisheries Research Institute (ICAR-CMFRI)

GitHub: [https://github.com/azeezpok](https://github.com/azeezpok)

## Citation

If you use or adapt the analytical workflows in this repository, please acknowledge the repository and cite the relevant scientific publications associated with the application of these methods, where applicable.

---

*This repository is intended for research, educational, and scientific applications in fisheries spatial analysis and marine resource assessment.*
