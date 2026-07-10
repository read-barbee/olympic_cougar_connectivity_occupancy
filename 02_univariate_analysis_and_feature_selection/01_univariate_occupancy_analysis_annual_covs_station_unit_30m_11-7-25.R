#### Univariate occupancy analysis station unit 30m ####

# Author: Read Barbee

# Date:2023-10-12 

#Last updated: 2025-11-07

# Purpose: Fit and compare univariate stacked occupancy models to select features for global model



library(tidyverse)
library(sf)
library(terra)
library(ubms)
library(DataExplorer)
library(doParallel)
library(beepr)

################################ User-defined Parameters #################################


#########################################################################
##
##  1. Import stacked occupancy data
##
######################################################################

#activity/detection data
occ_dat <- read_csv("data/camera_data/master/ocp_onp_occ_dat_annual_covs_2_weeks_station_unit_30m_01-30-24.csv") %>% 
  mutate(onp_factor = as.factor(onp_factor),
         attractant_fixed = as.factor(attractant_fixed),
         bait_fixed = as.factor(bait_fixed),
         snare_fixed = as.factor(snare_fixed)) %>% 
  rename(year = nominal_year,
         cell_id = cell_id_30m) |> 
  relocate(cell_id, .before = everything())

#select relevant columns
cov_names <- occ_dat %>% 
  select(elevation:dens_all_roads_annual) %>% 
  select(!contains("usfs")) %>% 
  select(-aspect) %>% names()

#########################################################################
##
## 2. Check covariate distributions
##
##########################################################################

cov_check <- occ_dat %>% 
  select(elevation:dens_all_roads_annual) %>% 
  mutate(across(land_cover_usfs_annual:land_use_change_usfs_annual, as.factor))

#data overview
introduce(cov_check)
plot_intro(cov_check)

#check for missing values
plot_missing(cov_check)


#continuous histograms all
plot_histogram(cov_check)


#categorical bar plots
# plot_bar(cov_check %>% select(land_cover_usfs_annual, land_use_usfs_annual, land_use_change_usfs_annual))


#full report with all DataExplorer metrics
#create_report(steps, y="case_")


#########################################################################
##
## 3. Fit univariate logistics for initial screening
##
##########################################################################

#prepare data for logistic regressions
uni_log_dat <- occ_dat %>% 
  select(cell_id:utm_n, elevation:dens_all_roads_annual, contains("cougar_detections_binary"))

binary_detections <- uni_log_dat %>% 
  pivot_longer(cols = contains("cougar_detections_binary"), names_to = "name", values_to = "value") %>% group_by(cell_id, year) %>% summarize(det_count = sum(value, na.rm = T)) %>% ungroup()

uni_log_dat <- uni_log_dat %>% 
  select(!contains("cougar_detections_binary")) %>% 
  left_join(binary_detections, by=join_by(cell_id, year)) %>% 
  relocate(det_count, .before=elevation) %>% 
  mutate(det_bin = case_when(det_count > 0 ~ 1, .default = 0), .after = det_count)


#fit univariate models ~ 2.2 hours for 31 models
uni_fits_log <- list()
system.time(for(i in 1:length(cov_names)){
  cov <- cov_names[i]
  
  #construct the model formula with linear terms only
  form <- as.formula(paste0("det_bin ~ ", cov))
  
  
  uni_fits_log[[i]] <- glm(form, family=binomial, data=uni_log_dat)
  
  print(paste0(i, "/", length(cov_names)))
  
}) ; beep("fanfare")

#extract model fit attributes
tidy <- list()
conf_ints <- list()
for(i in 1:length(uni_fits_log)){
  tidy[[i]] <- broom::tidy(uni_fits_log[[i]])
  conf_ints[[i]] <- confint(uni_fits_log[[i]], level = 0.95) %>% as.data.frame() %>% rownames_to_column("name")
}

conf_ints <- bind_rows(conf_ints) %>% filter(name!="(Intercept)")

#create summary table
logit_dat <- bind_rows(tidy) %>% 
  filter(term!="(Intercept)") %>% 
  rename(name = term) %>% 
  left_join(conf_ints, by = join_by(name)) %>% 
  mutate(crosses_zero = case_when(`2.5 %` < 0 & `97.5 %` > 0 ~ TRUE,
                                  .default = FALSE))

#write_csv(logit_dat, "occu_uni_logit_fits_1-11-24.csv")

#########################################################################
##
##  4. Make objects for ubms
##
##########################################################################

#scale continuous covariates
occ_dat_scaled <- occ_dat %>% 
  mutate(across(c(elevation:precip_annual, popdens_hii_annual:dens_all_roads_annual), scale)) %>% 
  mutate(across(c(elevation:precip_annual, popdens_hii_annual:dens_all_roads_annual), as.numeric)) %>% 
  mutate(across(c(onp_factor, contains("attractant")), as.factor))
  
#remove station rows with missing covariate values
complete_cases <- occ_dat_scaled %>% 
  select(c(elevation:precip_annual, popdens_hii_annual:dens_all_roads_annual)) %>% 
  complete.cases()

occ_dat_complete <- occ_dat_scaled %>% 
  mutate(comp = complete_cases) %>% 
  filter(comp==TRUE)
  
#construct umf stack
nsite <- nrow(occ_dat_complete)
y <- occ_dat_complete %>% 
	dplyr::select(contains("detections")) %>% 
	as.matrix()

# Number of surveys detected per site
summary(rowSums(y, na.rm = TRUE))	

#subset covariates from dataframe for correlation analysis
covs_scaled <- occ_dat_complete %>% 
  select(station_name, year, onp_factor, attractant_fixed, bait_fixed, snare_fixed, elevation:dens_all_roads_annual)

eff <- occ_dat_complete %>%
  dplyr::select(contains("cam_days")) %>%
	as.matrix()

bait <- occ_dat_complete %>%
  dplyr::select(contains("bait_days")) %>%
  as.matrix()

snare <- occ_dat_complete %>%
  dplyr::select(contains("snare_days")) %>%
  as.matrix()

bait_count <- occ_dat_complete %>%
  dplyr::select(contains("bait_binary")) %>%
  as.matrix()

snare_count<- occ_dat_complete %>%
  dplyr::select(contains("snare_binary")) %>%
  as.matrix()

bait_binary<- occ_dat_complete %>%
  mutate(across(contains("bait_binary"), function(x){case_when(x > 0 ~ 1,
                                                               x == 0 ~0)})) %>% 
  dplyr::select(contains("bait_binary")) %>%
  as.matrix()

snare_binary<- occ_dat_complete %>%
  mutate(across(contains("snare_binary"), function(x){case_when(x > 0 ~ 1,
                                                               x == 0 ~0)})) %>% 
  dplyr::select(contains("snare_binary")) %>%
  as.matrix()


attractant_2lvl <- occ_dat_complete %>%
  dplyr::select(contains("attractant_2lvl")) %>%
  as.matrix()

attractant_3lvl <- occ_dat_complete %>%
  dplyr::select(contains("attractant_3lvl")) %>%
  as.matrix()

#create stack
umf_stack <- unmarkedFrameOccu(y = y, 
	siteCovs = covs_scaled,
	obsCovs = list(eff = eff,
	               bait = bait,
	               snare = snare,
	               bait_count = bait_count,
	               snare_count = snare_count,
	               bait_binary = bait_binary,
	               snare_binary = snare_binary,
	               attractant_2lvl = attractant_2lvl,
	               attractant_3lvl = attractant_3lvl)) #, survey = surveyID))
head(umf_stack)


#########################################################################
##
##  5. Inspect correlation of covariates
##
##########################################################################

corr_dat <- covs_scaled %>% 
	dplyr::select(-c(station_name, year))


cont <- covs_scaled %>% 
  select(onp_factor, attractant_fixed, elevation:dens_all_roads_annual, -aspect) %>% 
  mutate(across(contains("usfs"), round)) %>% 
  mutate(across(c(onp_factor, attractant_fixed, land_cover_usfs_annual:land_use_change_usfs_annual), as.factor)) %>% 
  dummify(select = c("onp_factor", "attractant_fixed",  "land_cover_usfs_annual", "land_use_usfs_annual", "land_use_change_usfs_annual")) %>%
  select(!contains("NA"))

#generate correlation matrix
cor_matrix <- cor(cont, use= "complete.obs")

#corrplot::corrplot(corr_dat, method = "number", type = "upper")
#ggsave(file = "covariate_correlation_plot.png")

threshold <- 0.0

high_cor_pairs <- which(abs(cor_matrix) >= threshold, arr.ind = TRUE)
high_cor_pairs <- high_cor_pairs[high_cor_pairs[, 1] != high_cor_pairs[, 2], ]

var1 <- vector()
var2 <- vector()
correlation <- vector()

for (i in 1:nrow(high_cor_pairs)) {
  var1[i] <- rownames(cor_matrix)[high_cor_pairs[i, 1]]
  var2[i] <- colnames(cor_matrix)[high_cor_pairs[i, 2]]
  correlation[i] <- cor_matrix[high_cor_pairs[i, 1], high_cor_pairs[i, 2]]
}

#ordered list of correlated covariates
cor_dat <- tibble(variables = paste0(var1, "_", var2), corr = correlation) %>% 
  arrange(desc(corr))

#the GGAlly package corrplot is more informative for numeric variables
GGally::ggcorr(corr_dat, label = TRUE)

#write_csv(cor_dat, "feature_selection/pairwise_cov_corr_occ_2_week_staion_unit_30m_02-01-24.csv")

#########################################################################
##
##  6. Determine best model for detection
##
##########################################################################

#null model
null <- stan_occu(~1 ~1, 
   data = umf_stack, chains = 3, iter = 1500, cores = 3)
null

#univariate

#study
study <- stan_occu(~I(onp_factor) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#attractant
attractant_2lvl <- stan_occu(~ scale(as.numeric(attractant_2lvl)) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

attractant_3lvl <- stan_occu(~ scale(as.numeric(attractant_3lvl)) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#attractant fixed
#attractant
attractant_fixed <- stan_occu(~ I(attractant_fixed) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#bait_fixed
bait_fixed <- stan_occu(~ I(bait_fixed) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#snare_fixed
snare_fixed <- stan_occu(~ I(snare_fixed) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#bait count
bait_count<- stan_occu(~ scale(as.numeric(bait_count)) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#snare count
snare_count<- stan_occu(~ scale(as.numeric(snare_count)) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#bait binary
bait_binary<- stan_occu(~ I(bait_binary) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#snare_binary
snare_binary<- stan_occu(~ I(snare_binary) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort
cam_days <- stan_occu(~scale(eff)  ~1, 
                      data = umf_stack, chains = 3, iter = 1500, cores = 3)

#bait
bait_days <- stan_occu(~scale(bait) ~1, 
                       data = umf_stack, chains = 3, iter = 1500, cores = 3)

#snare
snare_days <- stan_occu(~scale(snare) ~1, 
                        data = umf_stack, chains = 3, iter = 1500, cores = 3)


#multivariate

study_effort <- stan_occu(~scale(eff) + I(onp_factor) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort and bait
cam_bait <- stan_occu(~scale(eff) + scale(bait) ~1, 
                      data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort and snare
cam_snare <- stan_occu(~scale(eff) + scale(snare) ~1, 
                       data = umf_stack, chains = 3, iter = 1500, cores = 3)

#no significant interaction
#study_effort_int <- stan_occu(~scale(eff) + I(onp_det) + scale(eff)*I(onp_det) ~1, data = umf_stack, chains = 3, iter = 1500, cores = 3)

effort_attractant_2lvl <- stan_occu(~scale(eff) + scale(as.numeric(attractant_2lvl)) ~1, 
                      data = umf_stack, chains = 3, iter = 1500, cores = 3)

effort_attractant_3lvl <- stan_occu(~scale(eff) + scale(as.numeric(attractant_3lvl)) ~1, 
                                    data = umf_stack, chains = 3, iter = 1500, cores = 3)

effort_attractant_fixed <- stan_occu(~scale(eff) + I(attractant_fixed) ~1, 
                               data = umf_stack, chains = 3, iter = 1500, cores = 3)


# effort, study and attractant_fixed
effort_study_attractant_2lvl <- stan_occu(~scale(eff) + I(onp_factor) + scale(as.numeric(attractant_2lvl)) ~1, 
                                     data = umf_stack, chains = 3, iter = 1500, cores = 3)

effort_study_attractant_3lvl <- stan_occu(~scale(eff) + I(onp_factor) + scale(as.numeric(attractant_3lvl)) ~1, 
                                          data = umf_stack, chains = 3, iter = 1500, cores = 3)

# effort, study and attractant
effort_study_attractant_fixed <- stan_occu(~scale(eff) + I(onp_factor) + I(attractant_fixed) ~1, 
                                           data = umf_stack, chains = 3, iter = 1500, cores = 3)

# effort, bait and snare
cam_bait_snare <- stan_occu(~scale(eff) + scale(bait) + scale(snare) ~1, 
                   data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort, bait and snare count
effort_bait_count_snare_count <- stan_occu(~scale(eff) + scale(as.numeric(bait_count)) + scale(as.numeric(snare_count)) ~1, 
                            data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort, bait and snare binary
effort_bait_binary_snare_binary <- stan_occu(~scale(eff) + I(bait_binary) + I(snare_binary) ~1, 
                                           data = umf_stack, chains = 3, iter = 1500, cores = 3)

#effort, bait and snare binary
effort_bait_fixed_snare_fixed <- stan_occu(~scale(eff) + I(bait_fixed) + I(snare_fixed) ~1, 
                                             data = umf_stack, chains = 3, iter = 1500, cores = 3)

cam_study_bait_snare <- stan_occu(~scale(eff) + I(onp_factor) + scale(bait) + scale(snare) ~1, 
                            data = umf_stack, chains = 3, iter = 1500, cores = 3)


#make fit list
det_fits <- c(null, study, attractant_2lvl, attractant_3lvl, attractant_fixed, bait_fixed, snare_fixed, cam_days, bait_days, snare_days, bait_count, snare_count, bait_binary, snare_binary, study_effort, cam_bait, cam_snare, effort_attractant_2lvl, effort_attractant_3lvl, effort_attractant_fixed, effort_study_attractant_2lvl, effort_study_attractant_3lvl, effort_study_attractant_fixed, cam_bait_snare, cam_study_bait_snare, effort_bait_count_snare_count, effort_bait_binary_snare_binary, effort_bait_fixed_snare_fixed )

names(det_fits) <- c("null", "study", "attractant_2lvl", "attractant_3lvl", "attractant_fixed", "bait_fixed", "snare_fixed", "effort", "bait", "snare", "bait_count", "snare_count", "bait_binary", "snare_binary", "study_effort", "effort_bait", "effort_snare", "effort_attractant_2lvl", "effort_attractant_3lvl", "effort_attractant_fixed", "effort_study_attractant_2lvl", "effort_study_attractant_3lvl", "effort_study_attractant_fixed", "effort_bait_snare", "effort_study_bait_snare", "effort_bait_count_snare_count", "effort_bait_binary_snare_binary", "effort_bait_fixed_snare_fixed")

fit_list <- fitList(det_fits)


#extract model fit attributes
mod_sel_det <- modSel(fit_list, nullmod="null") %>% 
  rownames_to_column(var = "model")

estimates_det <- list()
waic_det <- list()
looic_det <- list()
ci90_det <- list()
for(i in 1:length(det_fits)){
  name <- names(det_fits)[i]
  terms <- summary(det_fits[[i]], "det") %>% 
    rownames_to_column(var = "term") %>% pull(term)
  
  estimates_det[[i]] <- summary(det_fits[[i]], "det") %>% 
    rownames_to_column(var = "term") %>% 
    filter(str_detect(term, "Intercept")== FALSE) %>% 
    mutate(model = name, .before = term)
  
  post_det <- extract(det_fits[[i]])
  beta_det <- post_det$beta_det
  
  quants <- list()
  for(j in 1:ncol(beta_det)){
  int <- beta_det[,j]
  quants[[j]] <- quantile(int, c(0.05, 0.95)) %>% enframe() %>% 
    pivot_wider(names_from = name, values_from = value) %>% 
    mutate(model = name,
           term = terms[j],.before = `5%`)
  }
  
  ci90_det[[i]] <- bind_rows(quants) %>%  filter(str_detect(term, "Intercept")== FALSE)
  
  waic_det[[i]] <- waic(det_fits[[i]])$estimates %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "metric") %>% 
    pivot_wider(names_from = "metric", values_from = c("Estimate", "SE")) %>% 
    mutate(model = name, .before = Estimate_elpd_waic)
  
  looic_det[[i]] <- tibble(
    model = name,
    looic = det_fits[[i]]@loo$looic 
  )
}

estimates_det <- bind_rows(estimates_det)
waic_det <- bind_rows(waic_det)
looic_det <- bind_rows(looic_det)
ci90_det <- bind_rows(ci90_det)

#create model summary table
occu_det_summ <- mod_sel_det %>% 
  left_join(estimates_det, by=join_by(model)) %>% 
  left_join(waic_det, by = join_by(model)) %>% 
  left_join(looic_det, by = join_by(model)) %>%
  left_join(ci90_det, by = join_by(model, term)) %>%
  relocate(elpd:weight, .after=Rhat) %>%
  relocate(`5%`, .after = `2.5%`) %>% 
  relocate(`95%`, .before = `97.5%`)

#write_csv(occu_det_summ, "/Users/tb201494/Library/CloudStorage/Box-Box/olympic_cougar_connectivity/feature_selection/occu_det_model_fits_14_day_station_unit_30m_02-01-24.csv")


#########################################################################
##
##  7. Fit univariate models with best detection model
##
##########################################################################

#### LINEAR MODELS ###

#### NULL MODEL ###

null_fit <- stan_occu(~ scale(eff) + I(onp_factor) ~ (1|station_name), data=umf_stack, chains=3, cores = 3, iter=1500)

traceplot(null_fit)

traceplot(null_fit, pars = "sigma_state", inc_warmup=TRUE)

null_fit_list <- list(null_fit)

names(null_fit_list) <- "null"


#fit univariate models ~ 2.2 hours for 31 models
uni_fits <- list()
system.time(for(i in 1:length(cov_names)){
  cov <- cov_names[i]
  
  #construct the model formula with linear terms only
  form <- as.formula(paste0("~ scale(eff) + I(onp_factor) ~ ", cov, " + (1|station_name)"))
  
  
  uni_fits[[i]] <- stan_occu(form, data = umf_stack, chains = 3, iter = 1500, cores = 3)
  
  print(paste0(i, "/", length(cov_names)))
  
}) ; beep("fanfare")


names(uni_fits) <- cov_names

fit_list <- fitList(uni_fits)


#extract model fit attributes
mod_sel <- modSel(fit_list) %>%   
  rownames_to_column(var = "model")


estimates <- list()
waic <- list()
looic <- list()
ci90 <- list()
for(i in 1:length(uni_fits)){
  estimates[[i]] <- summary(uni_fits[[i]], "state") %>% 
    rownames_to_column(var = "term") %>% 
    #filter(str_detect(term, "2")== TRUE) %>% 
    mutate(model = names(uni_fits)[i], .before = term)
  
  waic[[i]] <- waic(uni_fits[[i]])$estimates %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "metric") %>% 
    pivot_wider(names_from = "metric", values_from = c("Estimate", "SE")) %>% 
    mutate(model = names(uni_fits)[i], .before = Estimate_elpd_waic)
  
  looic[[i]] <- tibble(
    model = names(uni_fits)[i],
    looic = uni_fits[[i]]@loo$looic,
    p_loo = uni_fits[[i]]@loo$p_loo,
    elpd_loo = uni_fits[[i]]@loo$elpd_loo
  )
  
  post <- extract(uni_fits[[i]])
  beta_state <- post$beta_state
  int <- beta_state[,2]
  quant <- quantile(int, c(0.05, 0.95))
  
  ci90[[i]] <- enframe(quant) %>% 
    pivot_wider(names_from = name, values_from = value) %>% 
    mutate(model = names(uni_fits)[i], .before = `5%`)
  
  
  print(paste0(i, "/", length(uni_fits)))
}

estimates <- bind_rows(estimates)
waic <- bind_rows(waic)
looic <- bind_rows(looic)
ci90 <- bind_rows(ci90)

#create model summary table
occu_uni_summ <- mod_sel %>% 
  left_join(estimates, by=join_by(model)) %>% 
  left_join(ci90, by = join_by(model)) %>%
  left_join(waic, by = join_by(model)) %>% 
  left_join(looic, by = join_by(model)) %>%
  relocate(elpd:weight, .after=Rhat) %>% 
  relocate(`5%`, .after = `2.5%`) %>% 
  relocate(`95%`, .before = `97.5%`) %>% 
  filter(!str_detect(term, "sigma") | model=="null")

#write_csv(occu_uni_summ, "occu_uni_fits_cell_unit_30km_effort_study_2-01-24.csv")

#########################################################################
##
##  8. Fit quadratic univariate stacked occupancy models
##
##########################################################################

#~ 9 hours for 35 models. 6 hours for 31 models
uni_fits_quad <- list()
system.time(for (i in 1:length(cov_names)){
  
  cov <- cov_names[i]
  
  form <- as.formula(paste0("~ scale(eff) + I(onp_factor) ~", #remove standard intercept to be replace with stratum-based intercept
                            #fixed effects
                            cov, "+", "I(", cov,  "^2) + ",
                            #random intercept (strata)
                            "(1|station_name)"))
  
  
  uni_fits_quad[[i]] <- stan_occu(form, data=umf_stack, chains=3, iter=1500, cores = 3)
  
  print(paste0(i, "/", length(cov_names)))
  
}) 

#rename qudaratic covariates with "2" at the end
quad_names <- vector()
for(i in 1:length(cov_names)){
  old_name <- cov_names[i]
  quad_names[i] <- paste0(old_name, "2")
}

names(uni_fits_quad) <- quad_names

## extract values from fitted quadratic models

fit_list_quad <- fitList(uni_fits_quad)

mod_sel_quad <- modSel(fit_list_quad) %>%   
  rownames_to_column(var = "model")


estimates_quad <- list()
waic_quad <- list()
looic_quad <- list()
ci90_quad <- list()
for(i in 1:length(uni_fits_quad)){
  estimates_quad[[i]] <- summary(uni_fits_quad[[i]], "state") %>% 
    rownames_to_column(var = "term") %>% 
    filter(str_detect(term, "2")== TRUE) %>% 
    mutate(model = names(uni_fits_quad)[i], .before = term)
  
  waic_quad[[i]] <- waic(uni_fits_quad[[i]])$estimates %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "metric") %>% 
    pivot_wider(names_from = "metric", values_from = c("Estimate", "SE")) %>% 
    mutate(model = names(uni_fits_quad)[i], .before = Estimate_elpd_waic)
  
  looic_quad[[i]] <- tibble(
    model = names(uni_fits_quad)[i],
    looic = uni_fits_quad[[i]]@loo$looic,
    p_loo = uni_fits_quad[[i]]@loo$p_loo,
    elpd_loo = uni_fits_quad[[i]]@loo$elpd_loo
  )
  
  post <- extract(uni_fits_quad[[i]])
  beta_state <- post$beta_state
  int <- beta_state[,3]
  quant <- quantile(int, c(0.05, 0.95))
  
  ci90_quad[[i]] <- enframe(quant) %>% 
    pivot_wider(names_from = name, values_from = value) %>% 
    mutate(model = names(uni_fits_quad)[i], .before = `5%`)
    
    
  print(paste0(i, "/", length(uni_fits_quad)))
}

estimates_quad <- bind_rows(estimates_quad)
waic_quad <- bind_rows(waic_quad)
looic_quad <- bind_rows(looic_quad)
ci90_quad <- bind_rows(ci90_quad)

#create model summary table
occu_uni_summ_quad <- mod_sel_quad %>% 
  left_join(estimates_quad, by=join_by(model)) %>% 
  left_join(ci90_quad, by = join_by(model)) %>%
  left_join(waic_quad, by = join_by(model)) %>% 
  left_join(looic_quad, by = join_by(model)) %>%
  relocate(elpd:weight, .after=Rhat) %>% 
  relocate(`5%`, .after = `2.5%`) %>% 
  relocate(`95%`, .before = `97.5%`) %>% 
  filter(!str_detect(term, "sigma") | model=="null")


#write_csv(occu_uni_summ_quad, "occu_uni_fits_quad_14day_cam_bait_snare_01-23-24.csv")


#########################################################################
##
##  9. Create model summary table
##
##########################################################################

#combine all fits into a single list
all_fits <- c(uni_fits, uni_fits_quad)

all_fits_null <- c(all_fits, null_fit_list)

#convert to a ubms fitList
fit_list_full_null <- fitList(all_fits_null)

#extract model performance metrics
mod_sel_all <- ubms::modSel(fit_list_full_null) %>%   
  rownames_to_column(var = "model")


estimates_all <- list()
waic_all <- list()
looic_all <- list()
ci90_all <- list()
for(i in 1:length(all_fits_null)){
  name <- names(all_fits_null)[i]
  
  if(name == "null"){
    estimates_all[[i]] <- summary(all_fits_null[[i]], "state") %>% 
      rownames_to_column(var = "term") %>% 
      filter(str_detect(term, "Intercept")== TRUE) %>% 
      mutate(model = name, .before = term)
    
    post <- extract(all_fits_null[[i]])
    beta_state <- post$beta_state
    int <- beta_state[,1]
    quant <- quantile(int, c(0.05, 0.95))
  }else if(str_detect(name, "2") == TRUE){
    estimates_all[[i]] <- summary(all_fits_null[[i]], "state") %>% 
      rownames_to_column(var = "term") %>% 
      filter(str_detect(term, "2")== TRUE) %>% 
      mutate(model = name, .before = term)
    
    post <- extract(all_fits_null[[i]])
    beta_state <- post$beta_state
    int <- beta_state[,3]
    quant <- quantile(int, c(0.05, 0.95))
    
  } else{
  estimates_all[[i]] <- summary(all_fits_null[[i]], "state") %>% 
    rownames_to_column(var = "term") %>% 
    filter(str_detect(term, coll(name))== TRUE) %>% 
    mutate(model = name, .before = term)
  
  post <- extract(all_fits_null[[i]])
  beta_state <- post$beta_state
  int <- beta_state[,2]
  quant <- quantile(int, c(0.05, 0.95))
  
  }
  
  waic_all[[i]] <- waic(all_fits_null[[i]])$estimates %>% 
    as.data.frame() %>% 
    rownames_to_column(var = "metric") %>% 
    pivot_wider(names_from = "metric", values_from = c("Estimate", "SE")) %>% 
    mutate(model = name, .before = Estimate_elpd_waic)
  
  looic_all[[i]] <- tibble(
    model = names(all_fits_null)[i],
    looic = all_fits_null[[i]]@loo$looic,
    p_loo = all_fits_null[[i]]@loo$p_loo,
    elpd_loo = all_fits_null[[i]]@loo$elpd_loo
  )
  
  ci90_all[[i]] <- enframe(quant) %>% 
    pivot_wider(names_from = name, values_from = value) %>% 
    mutate(model = name, .before = `5%`)
  
  print(paste0(i, "/", length(all_fits_null)))
}

estimates_all <- bind_rows(estimates_all)
waic_all<- bind_rows(waic_all)
looic_all <- bind_rows(looic_all)
ci90_all <- bind_rows(ci90_all)


#combine estimates into a single table
occu_uni_summ_all <- mod_sel_all %>% 
  left_join(estimates_all, by=join_by(model)) %>% 
  left_join(ci90_all, by = join_by(model)) %>%
  left_join(waic_all, by = join_by(model)) %>% 
  left_join(looic_all, by = join_by(model)) %>%
  relocate(elpd:weight, .after=Rhat) %>% 
  relocate(`5%`, .after = `2.5%`) %>% 
  relocate(`95%`, .before = `97.5%`) %>% 
  filter(!str_detect(term, "sigma") | model=="null")

#export
#write_csv(occu_uni_summ_all, "occu_uni_fits_all_14day_effort_study_station_unit_30m_02-01-24.csv")

