#### Occupancy global model validation station unit ####

# Author: Read Barbee

# Date:2023-10-15

#Last updated: 2024-01-30

# Purpose: Validate global model

library(tidyverse)
library(sf)
library(terra)
library(ubms)
library(beepr)

#########################################################################
##
##  1. Import stacked occupancy data and cov stack for prediction
##
######################################################################

#activity/detection data
occ_dat <- read_csv("data/camera_data/master/ocp_onp_occ_dat_annual_covs_2_weeks_station_unit_30m_01-30-24.csv") %>% 
  mutate(onp_factor = as.factor(onp_factor),
         attractant_fixed = as.factor(attractant_fixed),
         bait_fixed = as.factor(bait_fixed),
         snare_fixed = as.factor(snare_fixed)) %>% 
  rename(year = nominal_year)

#raster stack for predictions
cov_stack_pred <- rast("data/spatial/raster/pred_stack_2023_occ_train_scaled_uncapped_11-10-25.tif")


###############################################################################

#2. Scale occupancy data and extract scaling attributes for prediction raster

###############################################################################

occ_dat_scaled <- occ_dat %>% 
  mutate(across(c(elevation:precip_annual, popdens_hii_annual:dens_all_roads_annual), scale)) 

#extract scaling attributes for prediction raster
scaling_parameters <- occ_dat_scaled %>% 
  select(elevation:precip_annual, popdens_hii_annual:dens_all_roads_annual, -aspect) %>%
  names() %>% 
  map_dfr(., ~ tibble(
    covariate = .x,
    center = attr(occ_dat_scaled[[.x]], "scaled:center"),
    scale  = attr(occ_dat_scaled[[.x]], "scaled:scale"))
  )

###############################################################################

#3. Scale prediction raster using scaling parameters from training data (only once)

###############################################################################

# cov_stack_pred_raw <- rast("/Users/tb201494/Desktop/Panthera/pumas/projects/olympic_connectivity_deer_elk_bear/01_data/spatial/raster/pred_stack_2023_raw_uncapped.tif")
# 
# pred_stack_mod <- cov_stack_pred_raw[[names(cov_stack_pred_raw) %in% scaling_parameters$covariate]]
# 
# scaled_rasts <- list()
# 
# for(i in 1:nlyr(pred_stack_mod)){
#   cov <- names(pred_stack_mod)[i]
# 
#   center_p <- scaling_parameters %>%
#     filter(covariate == !!cov) %>%
#     pull(center)
# 
#   scale_p <- scaling_parameters %>%
#     filter(covariate == !!cov) %>%
#     pull(scale)
# 
#   scaled_rasts[[i]] <- (pred_stack_mod[[i]] - center_p)/scale_p
# 
#   print(paste0(i, "/", nlyr(pred_stack_mod)))
# }
# 
# rm(cov_stack_pred_raw)
# 
# scaled_stack <- rast(scaled_rasts)
# 
# rm(scaled_rasts)
# 
# #names(scaled_stack) <- names(pred_stack_mod)
# 
# scaled_stack$`I(perc_tree_cov_annual^2)` <- scaled_stack$perc_tree_cov_annual^2
# 
# writeRaster(scaled_stack, "pred_stack_2023_occ_train_scaled_uncapped2_11-10-25.tif", overwrite = T)

# rm(cov_stack_pred_raw)
# rm(pred_stack_mod)
# rm(scaled_rasts)




#########################################################################
##
##  4. Make objects for ubms
##
##########################################################################

occ_dat_complete <- occ_dat_scaled

rm(occ_dat_scaled)

#prep data for unmarked stack
nsite <- nrow(occ_dat_complete)
y <- occ_dat_complete %>% 
  dplyr::select(contains("detections")) %>% 
  as.matrix()

# Number of surveys detected per site
summary(rowSums(y, na.rm = TRUE))	

eff <- occ_dat_complete %>%
  dplyr::select(contains("cam_days")) %>%
  as.matrix()

bait <- occ_dat_complete %>%
  dplyr::select(contains("bait_days")) %>%
  as.matrix()

snare <- occ_dat_complete %>%
  dplyr::select(contains("snare_days")) %>%
  as.matrix()

covs_scaled <- occ_dat_complete %>% 
  select(station_name, year, onp_factor, elevation:dens_all_roads_annual)


#build unmarked stack
umf_stack <- unmarkedFrameOccu(y = y, 
                               siteCovs = covs_scaled,
                               obsCovs = list(eff = eff,
                                              bait = bait,
                                              snare = snare))
head(umf_stack)

#########################################################################
##
##  5. Fit top model from univariate feature selection
##
##########################################################################

#p3_30m_v2
# top_mod <-  stan_occu(~ scale(eff) + I(onp_factor) ~ hii_annual + dens_all_roads_annual + evi_annual +  perc_nonveg_annual + mtpi + aspect_eastness + (1|station_name), data=umf_stack, chains=3, iter=10000, cores = 3)

#elpd_loo: -1821.9
#looic: 3643.8

top_mod <- readRDS("data/fitted_models/p3_30m_v2_occ_mod_fit_3-6-24.rds")


#Alternatively, test with the formulation of the top iSSF model
#Top SSA
# top_mod <-  stan_occu(~ scale(eff) + I(onp_factor) ~ npp_annual + popdens_hii_annual + dens_all_roads_annual + perc_nonveg_annual + perc_tree_cov_annual + I(perc_tree_cov_annual^2) + elevation + (1|station_name), data=umf_stack, chains=3, iter=10000, cores = 3)

#elpd_loo: -1820.3 
#looic: 3640.7

#########################################################################
##
##  6. Assess model fit
##
##########################################################################

top_mod_gof <- gof(top_mod)


#saveRDS(p3_30m_v2, "p3_30m_v2_occ_mod_fit_3-6-24.rds")

#########################################################################
##
##  7. Extract coefficients
##
##########################################################################

traceplot(top_mod, pars = "beta_state", inc_warmup=F)

#k-fold cross-validation
system.time(k_fold_test <- kfold(top_mod, K = 10))

#leave one out cross validation
loo_calc <- loo(top_mod)


mod_summ <- summary(top_mod, submodel="state") %>% 
  rownames_to_column("name") %>% 
  as_tibble() %>% 
  select(name, mean)

intercept <- mod_summ %>% 
  filter(name=="(Intercept)") %>% 
  pull(mean)

covs <- mod_summ %>% 
  filter(!(name %in% c("(Intercept)", "sigma [1|station_name]")))


cov_names <-  covs %>% 
  pull(name)

cov_names_sel <-  covs %>% 
  filter(str_detect(name, "2") == F) %>% 
  pull(name)
  
#subset relevant layers from covariate stack for prediction
cov_stack_sel <- cov_stack_pred[[cov_names_sel]]


#########################################################################
##
##  8. Make map
##
##########################################################################

#predict function runs out of memory
#test <- predict(p3_30m_v2, submodel = "state", newdata = cov_stack_sel)

#Generate predictions by multiplying each covariate layer by its coefficient estimate from the model
pred <- list()
for(j in 1:nrow(covs)){
  
  cf <- covs$mean[j]
  
  names <- cov_names
  
  if(str_detect(names[j], coll("2")) == T){
    tmp_str1 <- str_remove(names[j], coll("I("))
    tmp_str2 <- str_remove(tmp_str1, coll("^2)"))
    pred[[j]] <- cov_stack_sel[[tmp_str2]]^2 * cf
  } else{
    pred[[j]] <- cov_stack_sel[[names[j]]] * cf #breaks when mean coeff is 0
  }
  print(paste0(j, "/", nrow(covs)))
}


predictions <- intercept + Reduce("+", pred) #sum layers together
pred_vals <- terra::values(predictions) #convert raster to values for calculations
preds_exp <- plogis(pred_vals) #backtransform predictions from logit to prob scale


vals <- cov_stack_sel[[1]] %>% terra::setValues(preds_exp) #project those values onto the map

#vals <- rast("/Users/tb201494/Library/CloudStorage/Box-Box/olympic_cougar_connectivity/comparison_layers/occupancy/probability_of_use/occu_p3_30m_v2_predictions_max_cap_0_1_normalized_3-13-24.tif")
#preds_exp <- values(vals)

#writeRaster(vals, "occu_p3_30m_v2_predictions_raw_uncapped_11-10-25.tif")

#######################################################################
##
## 9. Bin predictions
##
##########################################################################

breaks <- quantile(preds_exp, probs = 0:10/10, na.rm = T)

binned <- terra::classify(vals, rcl=as.vector(breaks))

terra::plot(binned)

levels(binned) <- 1:10

#writeRaster(binned, "occu_p3_30m_v2_binned_predictions_uncapped_11-10-25.tif")

########################################################################
##
## 10. External validation with GPS locs
##
##########################################################################
locs <- read_csv("data/gps_data/06_test_data/test_dat_full_er_and_amt_rejects_2-20-24.csv")


eval_res <- locs %>% st_as_sf(coords = c("utm_e", "utm_n"), crs = 5070)

#extract binned predicted probability of use values for each used location
loc_preds<- terra::extract(binned, eval_res)[,2] %>% 
  as.numeric() %>% 
  na.omit() %>% 
  as.factor()

loc_preds2 <- loc_preds %>% 
  #as.numeric() %>% 
  enframe() %>% 
  #mutate(value = as.factor(value)) %>% 
  group_by(value) %>% 
  count() %>% 
  mutate(perc = (n/ length(loc_preds))) %>% 
  ungroup()

#plot proportion of test points in each bin. 
ggplot() +
  geom_bar(aes(x=loc_preds, y = after_stat((count/sum(count)*100)), fill = loc_preds)) +
  geom_text(
    aes(x = loc_preds2$value, y = loc_preds2$perc*100, label = scales::percent(loc_preds2$perc, accuracy = 0.01)),
    position = position_dodge(width = 1),
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_fill_manual(values = viridis::magma(10), na.value = NA, guide = guide_legend(reverse = FALSE), na.translate=FALSE) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(x = "Relative Probability of Use Class", y = "Percentage of Locations") +
  theme(legend.position = "none")

ggsave("p3_30m_v2_occ_preds_uncapped_ext_val_11-10-25.png", width = 7, height = 5, units = "in")

n_bins <- length(unique(loc_preds))

#calculate pearson correlation between the bin number and the proportion of used locations in each bin
cor_cv_res <- cor.test(x = 1:n_bins, y = as.numeric(table(loc_preds))/(length(loc_preds)/n_bins), method = "spearman", exact = FALSE)$estimate

cor_cv_res 

#########################################################################
##
##  11. Pie charts following Sells et al 2022
##
##########################################################################
loc_preds_df <- tibble(index = 1:length(loc_preds), vals = loc_preds) %>% 
  group_by(vals) %>% 
  summarize(prop = n()/nrow(.)) %>% 
  mutate(ypos = cumsum(prop)- 0.5*prop) %>% 
  mutate(csum = rev(cumsum(rev(prop))), 
         pos = prop/2 + lead(csum, 1),
         pos = if_else(is.na(pos), prop/2, pos))

#remove unnecessary percentage labels
prop2 <- loc_preds_df$prop
prop2[1:2] <- NA

ggplot(loc_preds_df, aes(x="", y=prop, fill=vals)) +
  geom_bar(stat="identity", width=1) +
  scale_fill_manual(values = viridis::magma(10), na.value = NA, guide = guide_legend(reverse = FALSE), na.translate=FALSE)+
  geom_text(aes(x=1.2, label = scales::percent(prop2, accuracy = 0.01)), position = position_stack(vjust =0.5), check_overlap=T, vjust = 0) + 
  guides(fill = guide_legend(title = "Group")) +
  scale_y_continuous(breaks = loc_preds_df$pos, labels = as.character(loc_preds_df$vals)) +
  coord_polar("y", start=0, direction = -1) +
  theme(axis.ticks = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(size = 15), 
        legend.position = "none", # Removes the legend
        panel.background = element_rect(fill = "white")) #+
  #ggtitle("Population: % Locations per Probability of Use Class 1 - 10") 

#ggsave("p3_30m_v2_ext_val_pie_cs_3-7-24.png", width = 7, height = 7, units = "in")

 
