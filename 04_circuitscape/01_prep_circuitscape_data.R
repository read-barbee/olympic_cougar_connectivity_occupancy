#### Prep Circuitscape ####

# Author: Read Barbee

# Date: 2024-01-12

#Last updated: 2026-07-10

# Purpose: Create input files for Circuitscape from predicted probability of use surface from occupancy model

################################ Libraries #################################
library(tidyverse)
library(sf)
library(terra)
library(beepr)

# resolution for Circuitscape input rasters
res <- 30

#########################################################################
##
##  1. Import projcted occupancy predictions
##
######################################################################

# occupancy predictions
occu_preds <- rast(
  "03_results/comparison_layers/occupancy/probability_of_use/01_raw/occu_p3_30m_v2_predictions_raw_uncapped_11-10-25.tif"
)

# study area polygon
op_poly <- st_read(
  "01_data/03_spatial/vector/ocp_study_area_poly_wa_only_10-30-23.gpkg"
)

#########################################################################
##
##  2. Make Circuitscape resistance file
##
##########################################################################
# From Koen et al. 2014:
#  We found that using nodes that were randomly located around the perimeter of the buffered
#  study area was less biased by node placement than randomly selecting nodes within the study
#  area. We also found that a buffer of ≥ 20% of the study area width was sufficient to remove the
#  effects of node placement on current density.

# Circuitscape wants values ranging from 1 to 100. Use stretch to increase range but maintain
#  relative values. Plot should look exactly the same as original.

# create template raster for masking and resampling at resolution defined in parameters
tmp_rast <- rast(
  vals = 0,
  extent = ext(occu_preds),
  crs = "EPSG:5070",
  resolution = res
)

# create a land mask using the study area polygon
op_ocean_mask <- mask(tmp_rast, op_poly, updatevalue = 1)

#calculate resistance from predicted probability of use surface from model
resistance <- 1 - occu_preds

# visualize output
terra::plot(resistance)

#stretch from 0 to 1 scale to 1 to 100 scale
resist_stretch <- stretch(resistance, minv = 1, maxv = 100)
plot(resist_stretch)

#set oceans as maximum resistance values
resist_ocean_masked <- mask(
  resist_stretch,
  op_ocean_mask,
  maskvalue = 1,
  updatevalue = 100
)

#set inland water bodies as high resistance but not as complete barriers
resist_ocean_masked2 <- resist_ocean_masked
resist_ocean_masked2[is.na(resist_ocean_masked2)] <- 90


#########################################################################
##
##  3. Make Circuitscape Node file
##
##########################################################################

# calculate 20% buffer distance around study area polygon
buffer_dist <- terra::width(vect(op_poly)) * 0.2

# buffer the study area polygon
ext_poly <- st_buffer(op_poly, buffer_dist)

mapview::mapview(list(op_poly, ext_poly))

#convert the polygon to a linestring
boundary <- st_boundary(ext_poly)

#sample points along the linestring
points <- st_line_sample(boundary, n = 20, type = "regular") %>%
  st_as_sf(crs = 5070)

mapview::mapview(raster::raster(resist_ocean_masked2)) +
  mapview::mapview(points)

# extract the coordinates of the nodes into a dataframe
nodes <- st_coordinates(points) %>%
  as_tibble() %>%
  select(-L1) %>%
  mutate(ID = 1:nrow(.), .before = X)


#########################################################################
##
##  4. Extend raster bounds to make sure they cover nodes
##
##########################################################################

r_extend <- st_buffer(ext_poly, 5000) %>% st_bbox() %>% ext()

r_final <- terra::extend(resist_ocean_masked2, r_extend, fill = 100)

mapview::mapview(raster::raster(r_final)) + mapview::mapview(points)

#########################################################################
##
##  5. Create constant current flow surface (all resistance values = 1)
##
##########################################################################

r_constant <- setValues(r_final, 1)

#########################################################################
##
##  6. Export Circuitscape input files
##
##########################################################################

# resistance raster
# writeRaster(r_final, "03_results/comparison_layers/occupancy/resistance/occu_p3_30m_v2_uncapped_inv_resistance_ocean_max_30m_05-26-25.tif", overwrite = T)

# constant resistance raster
# writeRaster(r_constant, "03_results/comparison_layers/occupancy/resistance/occu_constant_30m_05-26-25.tif", overwrite = T)

# nodes
#write_csv(nodes, "03_results/comparison_layers/occupancy/circuitscape/nodes/circuitscape_nodes_20_3-04-24.csv")

# ocean_mask
#writeRaster(op_ocean_mask, "01_data/03_spatial/raster/op_ocean_mask_30m.tif", overwrite = T)
