#### Process circuitscape outputs ####

# Author: Read Barbee

# Date:2026-07-10

# Purpose: Process circuitscape outputs and calculate normalized cumulative current density surface

################################ Libraries #################################
library(tidyverse)
library(terra)

#########################################################################

#1. Import circuitscape outputs

##########################################################################

#cumulative current density surface
main <- rast(
  "03_results/predictive surfaces/occupancy/circuitscape/occu_p3_30m_v2_uncapped_inv_resistance_ocean_max_30m_05-26-25/occu_p3_30m_v2_uncapped_inv_resistance_ocean_max_30m_05-26-25_cum_curmap.asc"
)
#constant current flow surface
constant <- rast(
  "03_results/predictive surfaces/occupancy/circuitscape/occu_p3_30m_v2_uncapped_inv_resistance_ocean_max_30m_05-26-25/occu_constant_30m_05-26-25_cum_curmap.asc"
)

op_ocean_mask <- rast("01_data/03_spatial/raster/op_ocean_mask_30m.tif")

# resample constant raster to match main raster resolution and extent (if needed)
constant <- resample(constant, main)

#########################################################################

#2. Calculate normalized cumulative current density surface

##########################################################################

normalized <- main / constant

###############################################################################

#3. Mask out non-land areas

###############################################################################

# extend ocean mask to match normalized raster extent
op_ocean_mask2 <- terra::extend(op_ocean_mask, ext(normalized), fill = 1)

# resample ocean mask to match normalized raster resolution
op_ocean_mask2 <- terra::resample(op_ocean_mask2, normalized, method = "near")

#mask out non-land areas from normalized raster
land_masked <- mask(normalized, op_ocean_mask2, maskvalue = 1, updatevalue = NA)

###############################################################################

#4. Cap continuous surface at 95% to mitigate effect of extreme values

###############################################################################

# calculate 95th quantile value
quant95 <- quantile(values(land_masked), c(0.95), na.rm = T)

# clamp values above 95th quantile to 95th quantile value
land_clamped <- clamp(land_masked, upper = quant95)

# stretch clamped values to range of 0-100
land_stretch <- stretch(land_clamped, 0, 100)

###############################################################################

#5. Bin normalized cumulative current flow surface (10 quantile bins)

###############################################################################

# extract values
pred_vals <- terra::values(land_stretch)

# define quantile breaks
breaks <- quantile(pred_vals, probs = 0:10 / 10, na.rm = T) #obtain 10 quantile values for preds
breaks_j <- breaks + (seq_along(breaks) * .Machine$double.eps) #add jitter to breaks

# reclassify based on breaks
binned <- terra::classify(land_stretch, rcl = as.vector(breaks_j)) # reclassify based on breaks

###############################################################################

#6. Export

###############################################################################

# normalized cumulative current density surface (land masked)
#writeRaster(land_masked, "03_results/comparison_layers/occupancy/circuitscape/cs_raw_p3_30m_v2_uncapped_ocean_max_30m_20_nodes_5-26-26.tif")

# 95 quantile capped normalized cumulative current density surface (land masked)
# writeRaster(land_stretch, "03_results/comparison_layers/occupancy/circuitscape/cs_occu_p3_30m_v2_uncapped_inv_res_ocean_max_95_vis_cap_30m_20_nodes_0_100_scale_05-26-26.tif")

# binned normalized cumulative current density surface
# writeRaster(binned, "03_results/comparison_layers/occupancy/circuitscape/cs_occu_p3_30m_v2_binned_uncapped_ocan_max_30m_inv_res_0.95_20_nodes_5-26-26.tif")
