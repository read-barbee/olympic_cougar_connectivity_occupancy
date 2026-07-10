#### Occupancy Tables and Figures ####

# Author: Read Barbee

# Date:2025-11-18 

# Purpose: Generate tables and figures in addition to those already generated through previous scripts in the workflow


################################ Libraries #################################
library(tidyverse)
library(ubms)
library(flextable)

###############################################################################

#1. Import data

###############################################################################

#activity/detection data
occ_dat <- read_csv("data/camera_data/master/ocp_onp_occ_dat_annual_covs_2_weeks_station_unit_30m_01-30-24.csv") %>% 
  mutate(onp_factor = as.factor(onp_factor),
         attractant_fixed = as.factor(attractant_fixed),
         bait_fixed = as.factor(bait_fixed),
         snare_fixed = as.factor(snare_fixed)) %>% 
  rename(year = nominal_year)

#########################################################################
##
##  2. Import top model from univariate feature selection
##
##########################################################################

top_mod <- readRDS("data/fitted_models/p3_30m_v2_occ_mod_fit_3-6-24.rds")

#########################################################################
##
##  3. Model coefficient plots and tables
##
##########################################################################

coeffs <- summary(top_mod, submodel = "state") %>% 
  rownames_to_column("Model term") %>% 
  as_tibble() %>% 
  filter(!(`Model term` %in% c("sigma [1|station_name]"))) %>% #, "(Intercept)"
  mutate(`Model term` = fct_recode(
    `Model term`,
    "Intercept" = "(Intercept)",
    "Human Impact Index" = "hii_annual",
    "Road Density (km/km2)" = "dens_all_roads_annual",
    "EVI" = "evi_annual",
    "% Non-vegetated Area" = "perc_nonveg_annual",
    "mTPI" = "mtpi",
    "Aspect (Eastness)" = "aspect_eastness"
  )) %>%
  mutate(`Model term`=fct_relevel(`Model term`,
                                  "Intercept",
                                  "mTPI",
                                  "Aspect (Eastness)",
                                  "EVI",
                                  "% Non-vegetated Area",
                                  "Human Impact Index",
                                  "Road Density (km/km2)"
  )) %>%
  arrange(`Model term`)

coeffs_exp <- coeffs %>% 
  mutate(across(mean:`97.5%`, exp))


#Tables

coeff_tab_raw <- flextable(coeffs) %>% 
  colformat_double(digits = 2) %>% 
  colformat_double(j = c("se_mean", "Rhat"), digits =4)
#width(width=1.7)

coeff_tab_exp <- flextable(coeffs_exp) %>% 
  colformat_double(digits = 2) %>% 
  colformat_double(j = c("se_mean", "Rhat"), digits =4)
#width(width=1.7)

# save_as_docx("raw coefficients" = coeff_tab_raw,
#              "exponentiated coefficients" = coeff_tab_exp,
#              path = "p3_30m_v2_occu_fixed_effect_coeff_tables_intercept_3-21-24.docx")
# 

#Plots 

#raw coeffs
ggplot(coeffs %>% mutate(`Model term` = fct_rev(`Model term`))) +
  geom_point(aes(x = mean, y=`Model term`)) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, y=`Model term`), height=0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(x = "Coefficient estimates", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 16),
    axis.text.x  = element_text(size = 16), # Tick labels on x-axis
    axis.title.x = element_text(size = 16)  # X-axis title (name)
  )

#ggsave("/Users/tb201494/Desktop/Panthera/pumas/projects/olympic_cougar_connectivity/figures/p3_30m_v2_raw_state_coeffs_9-23-25.png", width = 8, height = 7, units = "in")

#exponentiated coeffs
ggplot(coeffs_exp %>% mutate(`Model term` = fct_rev(`Model term`))) +
  geom_point(aes(x = mean, y=`Model term`)) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, y=`Model term`), height=0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  labs(x = "Coefficient estimates", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 16),
    axis.text.x  = element_text(size = 16), # Tick labels on x-axis
    axis.title.x = element_text(size = 16)  # X-axis title (name)
  )
#ggsave("/Users/tb201494/Desktop/Panthera/pumas/projects/olympic_cougar_connectivity/figures/p3_30m_v2_exp_state_coeffs_9-23-25.png", width = 8, height = 7, units = "in")


## Detection
coeffs_det <- summary(top_mod, submodel = "det") %>% 
  rownames_to_column("Model term") %>% 
  as_tibble() %>% 
  #filter(`Model term`!= "(Intercept)") %>% 
  mutate(`Model term` = fct_recode(
    `Model term`,
    "Intercept" = "(Intercept)",
    "Camera Days" = "scale(eff)",
    "Study" = "I(onp_factor)1"
  ))

coeffs_det_exp <- coeffs_det %>% 
  mutate(across(mean:`97.5%`, exp))

coeff_det_tab_raw <- flextable(coeffs_det) %>% 
  colformat_double(digits = 2) %>% 
  colformat_double(j = c("se_mean", "Rhat"), digits =4)

coeff_det_tab_exp <- flextable(coeffs_det_exp) %>% 
  colformat_double(digits = 2) %>% 
  colformat_double(j = c("se_mean", "Rhat"), digits =4)
#width(width=1.7)

# save_as_docx("raw coefficients" = coeff_det_tab_raw,
#              "exponentiated coefficients" = coeff_det_tab_exp,
#              path = "p3_30m_v2_occu_fixed_effect_coeff_tables_det_intercept_3-21-24.docx")


#raw coeffs
ggplot(coeffs_det %>% mutate(`Model term` = fct_rev(`Model term`))) +
  geom_point(aes(x = mean, y=`Model term`)) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, y=`Model term`), height=0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  labs(x = "Coefficient estimates", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 16),
    axis.text.x  = element_text(size = 16), # Tick labels on x-axis
    axis.title.x = element_text(size = 16)  # X-axis title (name)
  )
#ggsave("/Users/tb201494/Desktop/Panthera/pumas/projects/olympic_cougar_connectivity/figures/p3_30m_v2_raw_det_coeffs_9-23-25.png", width = 8, height = 7, units = "in")

#exponentiated coeffs
ggplot(coeffs_det_exp %>% mutate(`Model term` = fct_rev(`Model term`))) +
  geom_point(aes(x = mean, y=`Model term`)) +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`, y=`Model term`), height=0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
  labs(x = "Coefficient estimates", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 16),
    axis.text.x  = element_text(size = 16), # Tick labels on x-axis
    axis.title.x = element_text(size = 16)  # X-axis title (name)
  )

#ggsave("/Users/tb201494/Desktop/Panthera/pumas/projects/olympic_cougar_connectivity/figures/p3_30m_v2_exp_det_coeffs_9-23-25.png", width = 8, height = 7, units = "in")


#########################################################################
##
## 4. Data tables
##
##########################################################################

annual_station_count <- occ_dat %>% 
  group_by(year, onp_factor) %>% 
  count() %>% 
  mutate(onp_factor = case_when(onp_factor == 1 ~ "ONP",
                                onp_factor == 0 ~ "OCP"),
         year = as.factor(year)) %>% 
  rename(Year = year,
         Study = onp_factor)  #%>% 
#pivot_wider(names_from = Year, values_from = n)

annual_station_count_tab <- flextable(annual_station_count)

# save_as_docx("annual_station_count" = annual_station_count_tab ,
#              path = "occu_annual_station_count_tab_3-03-24.docx")


#annual cougar detections

det_count_tab <- occ_dat %>% 
  rowwise() %>% 
  mutate(effort = sum(c_across(contains("cam_days"))),
         detections = sum(c_across(contains("cougar")), na.rm=T),
         active_periods = sum(is.na(c_across(contains("cougar")))==F)) %>% 
  ungroup() %>% 
  select(station_id, station_name, year, onp_factor, effort, detections, active_periods) %>%
  mutate(year = as.factor(year)) %>% 
  group_by(year) %>% 
  summarize(effort = sum(effort),
            detected_periods = sum(detections),
            active_periods = sum(active_periods)) %>% 
  left_join(annual_station_count %>% rename(year = Year), by="year") %>% 
  select(Study, year, n, everything()) %>% 
  mutate(proportion_detected = round((detected_periods / active_periods), 4)) %>% 
  rename(n_stations = n)


det_count_f <- flextable(det_count_tab)


# save_as_docx("annual_cougar_count" = det_count_f,
#              path = "occu_annual_cougar_count_tab_3-03-24.docx")
# 


#proportion of stations with cougar detections across all years
test <- occ_dat %>% 
  rowwise() %>% 
  mutate(effort = sum(c_across(contains("cam_days"))),
         detections = sum(c_across(contains("cougar")), na.rm=T),
         active_periods = sum(is.na(c_across(contains("cougar")))==F)) %>% 
  ungroup() %>% 
  select(station_id, station_name, year, onp_factor, effort, detections, active_periods) %>% group_by(station_name) %>% 
  summarize(detections = sum(detections)) %>% 
  mutate(detected_binary = case_when(detections == 0 ~ 0,
                                     detections > 0 ~ 1))

stations_detected <- sum(test$detected_binary)

proportion_detected <- stations_detected / nrow(test)


