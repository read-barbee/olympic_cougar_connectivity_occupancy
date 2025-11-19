#### Process circuitscape outputs ####

# Author: Read Barbee

# Date:2025-11-18 

# Purpose: Process circuitscape outputs and calculate normalized cumulative current density surface


################################ Libraries #################################
library(tidyverse)
library(terra)

#########################################################################

#1. Import circuitscape outputs

##########################################################################

#cumulative current density surface
main <- rast("/Users/tb201494/Desktop/circuitscape/occupancy/resistance/max_capped/30m/3_cumulative_current/occu_resistance_max_cap_pairwise_30m_031124_cum_curmap.asc")

#constant current flow surface
constant <- rast("/Users/tb201494/Desktop/circuitscape/occupancy/resistance/constant/30m/cumulative_current/occu_top_resistance_constant_hard_cap_030424_cum_curmap.asc")

#########################################################################

#2. Calculate normalized cumulative current density surface

##########################################################################

normalized <- main/constant


###############################################################################

#3. Mask out non-land areas

###############################################################################

#create ocean mask
op_ocean_mask2 <- terra::extend(op_ocean_mask, ext(normalized), fill = 1)
op_ocean_mask2 <- terra::resample(op_ocean_mask2, normalized, method = "near")

#mask out non-land areas
land_masked <- mask(normalized, op_ocean_mask2, maskvalue = 1, updatevalue = NA)

#writeRaster(land_masked, "raw_p3_30m_v2_pairwise_connectivity_max_cap_30m_20_nodes_3-13-24.tif")

###############################################################################

#4. Bin normalized cumulative current flow surface

###############################################################################
#bin counts by quantile
pred_vals <- terra::values(land_masked)


breaks <- quantile(pred_vals, probs = 0:10/10, na.rm = T) #obtain 10 quantile values for preds
breaks_j <- breaks + (seq_along(breaks) * .Machine$double.eps) #add jitter to breaks
binned <- terra::classify(land_masked, rcl=as.vector(breaks_j))

#writeRaster(binned, "binned_p3_30m_v2_pairwise_connectivity_max_cap_30m_20_nodes_3-13-24.tif")


###############################################################################

#5. Cap continuous surface at 95% for visualization (optional)

###############################################################################

quans95 <- quantile(values(land_masked),c(0.95), na.rm=T)

land_clamped <- clamp(land_masked, upper = quant95)

land_stretch <- stretch(land_clamped, 0, 100)

#writeRaster(land_stretch, "raw_p3_30m_v2_pairwise_connectivity_max_cap_30m_20_nodes_0_100_scale_3-13-24.tif")
