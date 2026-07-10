#### Pairwise raster surface correlation ####

# Author: Read Barbee

# Date:2024-01-16

#Last updated: 2026-05-28

# Purpose:

################################ Libraries #################################
library(tidyverse)
library(raster)
library(mapview)
library(GGally)
library(flextable)


normalize_raster <- function(raster) {
  preds_exp <- values(raster)
  x.min <- quantile(preds_exp, 0.025, na.rm = T) # omit the extremes
  x.max <- quantile(preds_exp, 0.975, na.rm = T)
  preds_exp[preds_exp > x.max] <- x.max
  preds_exp[preds_exp < x.min] <- x.min
  x.range <- x.max - x.min
  predictions. <- (preds_exp - x.min) / x.range

  vals <- raster %>% terra::setValues(predictions.)

  return(vals)
}


#########################################################################
##
##  1. Raw ssf and circuitscape connectivity map correlations
##
######################################################################

#step selection simulation
ssf_sim_raw <- raster(
  "03_results/comparison_layers/ssf/simulation/ssf_sim_paths_raw_counts_200000p_4380s_both_sides_I5_30m_uncapped_10-31-25.tif"
)

#occupancy predictions
occu_raw <- raster(
  "03_results/comparison_layers/occupancy/probability_of_use/occu_p3_30m_v2_predictions_raw_uncapped_11-10-25.tif"
)

#normalized cumulative current density (occupancy)
circuitscape_raw <- raster(
  "03_results/comparison_layers/occupancy/circuitscape/cs_occu_p3_30m_v2_uncapped_inv_res_ocean_max_95_vis_cap_30m_20_nodes_0_100_scale_05-26-26.tif"
)

#expert opinion
expert_raw <- raster(
  "03_results/comparison_layers/expert/wsdot_habitat_ocean_masked_3-14-24.tif"
)

#crop occupancy layers to match extent of ssf layers
occu_crop <- crop(occu_raw, ssf_sim_raw)
cs_crop <- crop(circuitscape_raw, ssf_sim_raw)

#resample surfaces to match
ssf_sim_exp_resample <- alignExtent(ssf_sim_raw, expert_raw)
occu_exp_resample <- resample(occu_raw, expert_raw)
occu_cs_exp_resample <- resample(circuitscape_raw, expert_raw)

#extract matrices of raster values
ssf_sim_vals_raw <- values(ssf_sim_raw)
occu_vals_raw <- values(occu_crop)
cs_vals_raw <- values(cs_crop)
expert_vals_raw <- values(expert_raw)

# Combine matrices into a 3D array
all_matrices <- cbind(
  ssf_sim_vals_raw,
  occu_vals_raw,
  cs_vals_raw,
  expert_vals_raw
)

#calculate pixelwise correlations at 30m
cor_test <- cor(all_matrices, method = "pearson", use = "pairwise.complete.obs")


#ggcorr(all_matrices2, method = c("pairwise.complete.obs", "pearson"), label = TRUE)

#Whole raster correlation
#note: scaling doesn't change the correlation
#raw correlation is lower than binned correlation

ssf_sim_occu_pred_raw <- cor(
  ssf_sim_vals_raw,
  occu_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_occu_cs_raw <- cor(
  ssf_sim_vals_raw,
  cs_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_expert_raw <- cor(
  ssf_sim_vals_raw,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_occu_cs_raw <- cor(
  occu_vals_raw,
  cs_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_expert_raw <- cor(
  occu_vals_raw,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_cs_expert_raw <- cor(
  cs_vals_raw,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)


raw_cors <- c(
  ssf_sim_occu_pred_raw,
  ssf_sim_occu_cs_raw,
  ssf_sim_expert_raw,
  occu_pred_occu_cs_raw,
  occu_pred_expert_raw,
  occu_cs_expert_raw
)

#########################################################################
##
##  2. Try with binned_layers
##
######################################################################

ssf_sim_binned <- raster(
  "03_results/comparison_layers/ssf/simulation/ssf_sim_paths_binned_counts_200000p_4380s_both_sides_I5_30m_uncapped_10-31-25.tif"
)

occu_binned <- raster(
  "03_results/comparison_layers/occupancy/probability_of_use/occu_p3_30m_v2_binned_predictions_uncapped_11-10-25.tif"
)

circuitscape_binned <- raster(
  "03_results/comparison_layers/occupancy/circuitscape/cs_occu_p3_30m_v2_binned_uncapped_ocan_max_30m_inv_res_0.95_20_nodes_5-26-26.tif"
)

# expert_binned <- raster(
#   "results/comparison_layers/expert/wsdot_habitat_binned_3-14-24.tif"
# )

#crop occupancy layers to match extent of ssf layers
occu_crop_binned <- crop(occu_binned, ssf_sim_binned)
cs_crop_binned <- crop(circuitscape_binned, ssf_sim_binned)


#extract matrices of raster values
ssf_sim_vals_binned <- values(ssf_sim_binned)
occu_vals_binned <- values(occu_crop_binned)
cs_vals_binned <- values(cs_crop_binned)
expert_vals_binned <- values(expert_binned)


# Combine matrices into a 3D array
all_matrices_binned <- cbind(
  ssf_sim_vals_binned,
  occu_vals_binned,
  cs_vals_binned,
  expert_vals_binned
)


cor_test_binned <- cor(
  all_matrices_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)

ssf_sim_occu_pred_binned <- cor(
  ssf_sim_vals_binned,
  occu_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_occu_cs_binned <- cor(
  ssf_sim_vals_binned,
  cs_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_expert_binned <- cor(
  ssf_sim_vals_binned,
  expert_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_occu_cs_binned <- cor(
  occu_vals_binned,
  cs_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_expert_binned <- cor(
  occu_vals_binned,
  expert_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_cs_expert_binned <- cor(
  cs_vals_binned,
  expert_vals_binned,
  method = "pearson",
  use = "pairwise.complete.obs"
)

binned_cors <- c(
  ssf_sim_occu_pred_binned,
  ssf_sim_occu_cs_binned,
  ssf_sim_expert_binned,
  occu_pred_occu_cs_binned,
  occu_pred_expert_binned,
  occu_cs_expert_binned
)

#########################################################################
##
##  3. Try with normalized layers (0-1)
##
######################################################################

ssf_sim_norm <- normalize_raster(ssf_sim_raw)

occu_norm <- normalize_raster(occu_crop)

circuitscape_norm <- normalize_raster(cs_crop)

ssf_sim_vals_norm <- values(ssf_sim_norm)
occu_vals_norm <- values(occu_norm)
cs_vals_norm <- values(circuitscape_norm)


# Combine matrices into a 3D array
all_matrices_norm <- cbind(
  ssf_sim_vals_norm,
  occu_vals_norm,
  cs_vals_norm,
  expert_vals_raw
)

#all_matrices2 <- cbind(ssf_sim_vals_raw, occu_vals_raw, cs_vals_raw)

cor_test_norm <- cor(
  all_matrices_norm,
  method = "pearson",
  use = "pairwise.complete.obs"
)


ssf_sim_occu_pred_norm <- cor(
  ssf_sim_vals_norm,
  occu_vals_norm,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_occu_cs_norm <- cor(
  ssf_sim_vals_norm,
  cs_vals_norm,
  method = "pearson",
  use = "pairwise.complete.obs"
)
ssf_sim_expert_norm <- cor(
  ssf_sim_vals_norm,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_occu_cs_norm <- cor(
  occu_vals_norm,
  cs_vals_norm,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_pred_expert_norm <- cor(
  occu_vals_norm,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)
occu_cs_expert_norm <- cor(
  cs_vals_norm,
  expert_vals_raw,
  method = "pearson",
  use = "pairwise.complete.obs"
)


norm_cors <- c(
  ssf_sim_occu_pred_norm,
  ssf_sim_occu_cs_norm,
  ssf_sim_expert_norm,
  occu_pred_occu_cs_norm,
  occu_pred_expert_norm,
  occu_cs_expert_norm
)

cor_names <- c(
  "SSF_Occupancy",
  "SSF_Connectivity",
  "SSF_Expert",
  "Occupancy_Connectivity",
  "Occupancy_Expert",
  "Connectivity_Expert"
)


cor_tab <- tibble(
  Comparison = cor_names,
  `Continuous (RAW)` = raw_cors,
  `Continuous (Normalized)` = norm_cors,
  `Quantile Binned` = binned_cors
)


cor_tab_f <- flextable(cor_tab) %>%
  colformat_num(digits = 2) %>%
  width(width = 1.9)


# save_as_docx("pairwise correlations" = cor_tab_f,
#              path = "pairwise_correlations_v1_3-15-24.docx")

#########################################################################
##
##  4. 1km local correlations (RAW)
##
######################################################################
tmp_rast200 <- terra::rast(
  extent = terra::ext(ssf_sim_raw),
  crs = "EPSG:5070",
  vals = 0,
  resolution = 200
) %>%
  raster()

#ssf_sim_stretch <- stretch(ssf_sim_raw, minv = 1, maxv = 100)

ssf_sim_raw200 <- resample(ssf_sim_raw, tmp_rast200)

occu_raw200 <- resample(occu_crop, tmp_rast200)

circuitscape_raw200 <- resample(cs_crop, tmp_rast200)

expert_raw200 <- resample(expert_raw, tmp_rast200)


ssf_sim_occu_pred_local_1km <- corLocal(
  ssf_sim_raw200,
  occu_raw200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_occu_cs_local_1km <- corLocal(
  ssf_sim_raw200,
  circuitscape_raw200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_expert_local_1km <- corLocal(
  ssf_sim_raw200,
  expert_raw200,
  ngb = 5,
  method = "pearson"
)

occu_pred_occu_cs_local_1km <- corLocal(
  occu_raw200,
  circuitscape_raw200,
  ngb = 5,
  method = "pearson"
)

occu_pred_expert_local_1km <- corLocal(
  occu_raw200,
  expert_raw200,
  ngb = 5,
  method = "pearson"
)

occu_cs_expert_local_1km <- corLocal(
  circuitscape_raw200,
  expert_raw200,
  ngb = 5,
  method = "pearson"
)


tmp_mask <- sf::st_read("/Users/tb201494/Desktop/temp_mask.shp")

occu_pred_expert_local_masked <- mask(
  occu_pred_expert_local_1km,
  tmp_mask,
  inverse = TRUE
)

ssf_sim_expert_local_1km_masked <- mask(
  ssf_sim_expert_local_1km,
  tmp_mask,
  inverse = TRUE
)

# writeRaster(ssf_sim_occu_pred_local_1km, "ssf_sim_occu_pred_local_cor_1km_3-15-24.tif")
#writeRaster(ssf_sim_occu_cs_local_1km , "ssf_sim_occu_cs_local_1km_cor_5-28-26.tif")
#writeRaster(ssf_sim_expert_local_1km_masked , "ssf_sim_expert_local_masked_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_pred_occu_cs_local_1km , "occu_pred_occu_cs_local_1km_cor_1km_3-15-24.tif")
#writeRaster(occu_pred_expert_local_masked  , "occu_pred_expert_local_masked_cor_1km_3-19-24.tif")
#writeRaster(occu_cs_expert_local_masked   , "occu_cs_expert_local_masked_cor_1km_3-15-24.tif")

#########################################################################
##
##  5. 1km local correlations (Norm)
##
######################################################################

ssf_sim_norm200 <- resample(ssf_sim_norm, tmp_rast200)

occu_norm200 <- resample(occu_norm, tmp_rast200)

circuitscape_norm200 <- resample(circuitscape_norm, tmp_rast200)

expert_norm200 <- resample(expert_raw, tmp_rast200)


ssf_sim_occu_pred_local_norm_1km <- corLocal(
  ssf_sim_norm200,
  occu_norm200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_occu_cs_local_norm_1km <- corLocal(
  ssf_sim_norm200,
  circuitscape_norm200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_expert_local_norm_1km <- corLocal(
  ssf_sim_norm200,
  expert_raw200,
  ngb = 5,
  method = "pearson"
)

occu_pred_occu_cs_local_norm_1km <- corLocal(
  occu_norm200,
  circuitscape_norm200,
  ngb = 5,
  method = "pearson"
)

occu_pred_expert_local_norm_1km <- corLocal(
  occu_norm200,
  expert_norm200,
  ngb = 5,
  method = "pearson"
)

occu_cs_expert_local_norm_1km <- corLocal(
  circuitscape_norm200,
  expert_norm200,
  ngb = 5,
  method = "pearson"
)


# writeRaster(ssf_sim_occu_pred_local_norm_1km, "ssf_sim_occu_pred_local_norm_cor_1km_3-15-24.tif")
# writeRaster(ssf_sim_occu_cs_local_norm_1km , "ssf_sim_occu_cs_local_norm_1km_cor_1km_3-15-24.tif")
# writeRaster(ssf_sim_expert_local_norm_1km , "ssf_sim_expert_local_norm_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_pred_occu_cs_local_norm_1km , "occu_pred_occu_cs_local_norm_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_pred_expert_local_norm_1km  , "occu_pred_expert_local_norm_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_cs_expert_local_norm_1km   , "occu_cs_expert_local_norm_1km_cor_1km_3-15-24.tif")

#########################################################################
##
##  6. 1km local correlations (Binned)
##
######################################################################

ssf_sim_binned200 <- resample(
  as.factor(ssf_sim_binned),
  method = "ngb",
  tmp_rast200
)

occu_binned200 <- resample(
  as.factor(occu_crop_binned),
  method = "ngb",
  tmp_rast200
)

circuitscape_binned200 <- resample(
  as.factor(cs_crop_binned),
  method = "ngb",
  tmp_rast200
)

expert_binned200 <- resample(
  as.factor(expert_binned),
  method = "ngb",
  tmp_rast200
)


ssf_sim_occu_pred_local_binned_1km <- corLocal(
  ssf_sim_binned200,
  occu_binned200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_occu_cs_local_binned_1km <- corLocal(
  ssf_sim_binned200,
  circuitscape_binned200,
  ngb = 5,
  method = "pearson"
)

ssf_sim_expert_local_binned_1km <- corLocal(
  ssf_sim_binned200,
  expert_binned200,
  ngb = 5,
  method = "pearson"
)

occu_pred_occu_cs_local_binned_1km <- corLocal(
  occu_binned200,
  circuitscape_binned200,
  ngb = 5,
  method = "pearson"
)

occu_pred_expert_local_binned_1km <- corLocal(
  occu_binned200,
  expert_binned200,
  ngb = 5,
  method = "pearson"
)

occu_cs_expert_local_binned_1km <- corLocal(
  circuitscape_binned200,
  expert_binned200,
  ngb = 5,
  method = "pearson"
)

# writeRaster(ssf_sim_occu_pred_local_binned_1km, "ssf_sim_occu_pred_local_binned_cor_1km_3-15-24.tif")
# writeRaster(ssf_sim_occu_cs_local_binned_1km , "ssf_sim_occu_cs_local_binned_1km_cor_1km_3-15-24.tif")
# writeRaster(ssf_sim_expert_local_binned_1km , "ssf_sim_expert_local_binned_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_pred_occu_cs_local_binned_1km , "occu_pred_occu_cs_local_binned_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_pred_expert_local_binned_1km  , "occu_pred_expert_local_binned_1km_cor_1km_3-15-24.tif")
# writeRaster(occu_cs_expert_local_binned_1km   , "occu_cs_expert_local_binned_1km_cor_1km_3-15-24.tif")
