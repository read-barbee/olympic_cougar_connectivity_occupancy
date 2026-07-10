#### Define human-dominated areas  ####

# Author: Read Barbee

# Date: 2026-07-08

# Project: Olympic Cougar Connectivity

# Purpose: Define human-dominated areas to use to calculate summary statistics for ssf-occupancy correlation in human-dominated vs non-human-dominated landscapes

# Inputs:
# 1. Human population raster

# Outputs:
# 1. Human-dominated area polygons

# Actions:
# 1. Import human population raster
# 2. Create binary mask for human-dominated areas
# 3. Convert mask to polygons

# Definitions:
# Human-dominated areas: Regions with high human population density

# Notes:

################################ Libraries #################################
library(terra)

################################ Parameters #################################

cov_stack_path <- "/Volumes/Reads_Seagate/ms_thesis/covariates/annual_covs_01-07-24/30m/cov_stack_2023.tif"

threshold <- 6 # threshold for high human population (1-10)

################################ Operations #################################
### 1. Import data ##############################################################
cov_stack <- rast(cov_stack_path)

### 2. Isolate human population driver raster ##############################################################

pop_hii <- cov_stack$popdens_hii_annual_2020

#check quantile value
#quant <- global(pop_hii, fun = quantile, probs = 0.9, na.rm = TRUE)

### 3. Create binary mask raster for high human population based on threshold ##############################################################

human_pop_mask <- ifel(pop_hii >= threshold, 1, 0)

### 4. Export ##############################################################

writeRaster(
  human_pop_mask,
  "01_data/03_spatial/raster/human_pop_mask_0.9_quant_6.tif",
  overwrite = TRUE
)
