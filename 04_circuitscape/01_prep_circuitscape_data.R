#### Prep Circuitscape ####

# Author: Read Barbee

# Date:2024-01-12

#Last updated: 2024-01-12

# Purpose:

################################ Libraries #################################
library(tidyverse)
library(sf)
library(terra)
library(beepr)


#########################################################################
##
##  1. Import projcted occupancy predictions
##
######################################################################

#occupancy prediction raster
occu_preds <- rast("/Users/tb201494/Desktop/circuitscape/occupancy/resistance/max_capped/30m/1_occupancy/occu_p3_30m_v2_predictions_max_cap_3-06-24.tif")

#load study area polygon
op_poly <- st_read("data/Habitat_Covariates/study_area_polys/ocp_study_area_poly_wa_only_10-30-23.shp")

#estuary mask
estu_mask <- st_read("data/Habitat_Covariates/washington_water_polygons/op_estuary_mask_3-6-24.shp")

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

tmp_rast <- rast(vals = 0, extent = ext(occu_preds), crs = "EPSG:5070", resolution = 30)

op_ocean_mask <- mask(tmp_rast, op_poly, updatevalue = 1)

#calculate resistance from predicted probability of use surface from model
resistance <- 1 - occu_preds
terra::plot(resistance)


#stretch from 0 to 1 scale to 1 to 100 scale
resist_stretch <- stretch(resistance, minv = 1, maxv = 100)
plot(resist_stretch)

#set oceans as low resistance values
resist_ocean_masked <- mask(resist_stretch, op_ocean_mask, maskvalue = 1, updatevalue = 1)

#set inland water bodies as high resistance but not as complete barriers
resist_ocean_masked2 <- resist_ocean_masked
resist_ocean_masked2[is.na(resist_ocean_masked2)] <- 90

#set estuaries to max resistance to prevent unrealistic flow 
estu_masked <- mask(resist_ocean_masked2, estu_mask, updatevalue = 100, inverse = TRUE)

#writeRaster(resist_ocean_masked2, "occu_ssf_global_circuitscape_resistance_v1_1-12-24.tif")

#########################################################################
##
##  3. Make Circuitscape Node file
##
##########################################################################

#calculate 20% buffer distance
buffer_dist <- terra::width(vect(op_poly))*0.2

ext_poly <- st_buffer(op_poly, buffer_dist)

mapview::mapview(list(op_poly, ext_poly))

#convert the polygon to a linestring
boundary <- st_boundary(ext_poly)
#sample points along the linestring
points <-  st_line_sample(boundary, n = 20, type = "regular") %>% st_as_sf(crs = 5070)

mapview::mapview(raster::raster(resist_ocean_masked2)) + mapview::mapview(points)


nodes <- st_coordinates(points) %>% as_tibble() %>% select(-L1) %>% mutate(ID = 1:nrow(.), .before=X)


#write_csv(nodes, "circuitscape_nodes_20_3-04-24.csv")

#########################################################################
##
##  4. Extend raster bounds to make sure they cover nodes
##
##########################################################################

r_extend <- st_buffer(ext_poly, 5000) %>% st_bbox() %>% ext()

r_final <- terra::extend(estu_masked, r_extend, fill = 1)

r_constant <- setValues(r_final, 1)

mapview::mapview(raster::raster(r_final)) + mapview::mapview(points)

nodes_v <- vect(nodes, geom=c("X", "Y"), crs = "EPSG:5070", keepgeom=TRUE)

nodes_tiff <- terra::rasterize(nodes_v, r_final, background = 0, fun = length)

###############################################################################

#5. Export

###############################################################################

#resistance layer
writeRaster(r_final, "ssf_sim_resistance_na_cap_30m_3-08-24.tif", overwrite=T)

#constant layer
#writeRaster(r_constant, "occu_p3_30m_v2_circuitscape_resistance_constant_max_cap_30m_3-06-24.tif", overwrite=T)

#node_layer
#writeRaster(nodes_tiff2, "occu_ssf_global_circuitscape_nodes_20_300m_v1_1-16-24.tif", overwrite=T)
