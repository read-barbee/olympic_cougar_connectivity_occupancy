#### Univariate occupancy analysis ####

# Author: Read Barbee

# Date:2023-10-12 

#Last updated: 2024-02-01

# Purpose: Add covariate values to combined occupancy data



library(tidyverse)
library(sf)
library(terra)
library(ubms)
library(beepr)

################################ User-defined Parameters #################################

#  Sampling occasion specs
survey_period <- "day" 
number_of_periods <- 14 # how many days you want each survey to be

cov_folder_path <- "/Volumes/Reads_Seagate/ms_thesis/covariates/annual_covs_01-07-24/30m"


################################ Functions #################################
#function to make intervals based on julian day
make_int_j_day <- function(x, j_day_col, time_int = "days", increment = 14){
  
  j_day_vec <- x %>% pull({{j_day_col}})
  
  max_j_day <-  max(j_day_vec)
  min_j_day <-  min(j_day_vec)
  
  range_j_day <- max_j_day - min_j_day
  
  n_breaks <- range_j_day / increment
  
  breaks <- cut(j_day_vec, n_breaks, labels = FALSE)
  
  new <- x %>% mutate(interval = breaks)
  
  return(new)
  
}

#########################################################################
##
##  1. Import stacked occupancy data
##
##########################################################################

#activity/detection data
occ_dat <- read_csv("data/Camera_Data/master/no_covs/ocp_onp_occ_dat_long_corrected_11-18-25.csv")

occ_dat <- occ_dat %>% 
  mutate(station_name = substr(station_id, 1, nchar(station_id) - 5),
         nominal_year = substr(station_id, nchar(station_id) - 3, nchar(station_id)), .after=station_id)



#########################################################################
##
##  2. Import covariate stacks
##
##########################################################################


cov_files <- list.files(cov_folder_path, pattern = "\\.tif$", full.names = TRUE)

# Create an empty list to store the raster objects
cov_stacks <- list()

# Loop through each .tif file, import it, and assign the file name as the object name
for (tif_file in cov_files) {
  raster_name <- tools::file_path_sans_ext(basename(tif_file)) %>% str_remove(coll("_2km"))
  raster <- rast(tif_file)
  cov_stacks[[raster_name]] <- raster
}


#import static stack
static_stack <- rast("/Volumes/Reads_Seagate/ms_thesis/covariates/1km_buffer/static_stack_1km_buffer_11-29-23.tif")

#########################################################################
##
##  3. Format data for new survey interval
##
##########################################################################

# Note date column should be date format:
# $ date   : Date, format: "2009-05-02" "2009-08-10" "2009-05-14" ...

#check for missing days
missing_days <- which(!(1:365 %in% occ_dat$j_day ))

missing_dates <- list()
for(i in 1:length(missing_days)){
missing_dates[[i]] <- ymd("2020-01-01") + days(missing_days[i])
}

missing_dates


#Assign each row to an observation interval
obs_tmp1<- make_int_j_day(occ_dat, j_day, survey_period, number_of_periods) 


#calculate the maximum number of observations for each survey interval
obs_tmp2 <- obs_tmp1 %>%
  group_by(interval, station_id) %>% #station_id, #cell_id, year, nominal_year
  summarize(station_name = first(station_name),
            grid_id = first(grid_id),
            nominal_year = first(nominal_year),
            #cov_year = first(year),
            lon = first(lon),
            lat = first(lat),
            utm_e = first(utm_e),
            utm_n = first(utm_n),
            cam_days = sum(cam_status, na.rm = TRUE),
            bait_days = sum(bait_status, na.rm = TRUE),
            snare_days = sum(snare_status, na.rm = TRUE),
            cougar_detections_binary = case_when(all(is.na(cougar_detections_binary))==T ~NA,
                                                 sum(cougar_detections_binary, na.rm = TRUE) == 0 ~ 0,
                                                 sum(cougar_detections_binary, na.rm = TRUE) > 0 ~ 1)) %>% 
  ungroup() %>% 
  mutate(bait_binary = case_when(bait_days > 0 ~ 1,
                                 bait_days == 0 ~ 0),
         snare_binary = case_when(snare_days > 0 ~ 1,
                                  snare_days == 0 ~ 0),
         attractant_2lvl = case_when(bait_days > 0 | snare_days > 0 ~ 1,
                                bait_days == 0 & snare_days == 0 ~0),
         attractant_3lvl = case_when(bait_days > 0 & snare_days==0 ~ 1,
                                     bait_days == 0 & snare_days > 0 ~ 1,
                                     bait_days > 0 & snare_days > 0 ~ 2,
                                     bait_days == 0 & snare_days == 0 ~0),.after = snare_days)

w_obs <- obs_tmp2 %>% 
  arrange(interval, station_id, nominal_year) %>%
  pivot_wider(values_from = c(cam_days, bait_days, snare_days, bait_binary, snare_binary, attractant_2lvl, attractant_3lvl, cougar_detections_binary), names_from = interval) %>% 
  mutate(across(!contains("detections") , \(x) replace_na(x, 0))) %>% 
  mutate(onp_factor = case_when(grid_id == "ONP" ~ 1,
                             .default = 0), .after = nominal_year) %>% 
  as.data.frame() %>% 
  rename(year = nominal_year)

	
w_obs <- w_obs %>% 
  mutate(attractant_count =  rowSums(w_obs %>%
                                     select(contains("attractant_2lvl"))),
         bait_count =  rowSums(w_obs %>%
                                 select(contains("bait_binary"))),
         snare_count =  rowSums(w_obs %>%
                                  select(contains("snare_binary")))) %>% 
  mutate(attractant_fixed = case_when(attractant_count > 0 ~ 1,
                                      attractant_count == 0 ~ 0), 
         bait_fixed = case_when(bait_count > 0 ~ 1,
                                bait_count == 0 ~ 0),
         snare_fixed = case_when(snare_count > 0 ~ 1,
                                 snare_count == 0 ~ 0),
         .after = onp_factor) %>% 
  select(-c(attractant_count, bait_count, snare_count))
#########################################################################
##
##  4. Extract annual covariate values by year
##
##########################################################################

#make spatial points data frame
sf_pts <- w_obs %>% 
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>% 
  st_transform(crs = 5070)

#mapview::mapview(sf_pts)

#static covariates
sf_pts2 <- terra::extract(static_stack, sf_pts, cells = TRUE, bind = TRUE) %>%  st_as_sf(crs=5070)

#Function to extract annual covariates
extract_annual_covs <- function(df, cov_stack_list){
  #create year column
  df2 <- df %>%
    mutate(year = as.factor(year), .before = station_id)
  
  #split data by year
  df_split <- split(df2, df2$year)

  #assign names to split data
  names_df_split <- vector()
 for(i in 1:length(df_split)){
    names_df_split[i] <- as.character(df_split[[i]]$year[1])
 }
  names(df_split) <- names_df_split
  
  #define function to select the raster stack for the relevant year to extract from and extract the covariates
  extract_fun <- function(df_split, year){
    stack <- cov_stack_list[[paste0("cov_stack_", as.character(year))]]
    covs <- terra::extract(stack, vect(df_split), bind = TRUE)
    
    return(covs)
  }
  
  #apply the extraction function to each year
  df_split_covs <- list()
  for(i in 1:length(df_split)){
    names <- names(df_split)
    df_split_covs[[i]] <- extract_fun(df_split[[i]], names[i])
  }
  
  names(df_split_covs) <- names_df_split <- names
  
  remove_year_names <- function(df_split_covs){
    old_names <- names(df_split_covs)
    new_names <- vector()
    for(i in 1:length(old_names)){
      if(str_detect(old_names[i], coll("annual_20"))){
        new_names[i] <- substr(old_names[i], 1, nchar(old_names[i]) - 5)
      } else{
        new_names[i] <- old_names[i]
      }
    }
    
    names(df_split_covs) <- new_names
    
    return(df_split_covs)
  }
  
  #apply renaming function
  covs_renamed <- map(df_split_covs, remove_year_names)
  
  #bind all years together 
  df_covs_final <- covs_renamed %>% 
    map(as.data.frame) %>% 
    bind_rows()
  
  return(df_covs_final)
  
}


#apply annual extraction function
occ_dat_all_covs <- extract_annual_covs(sf_pts2, cov_stacks) %>% 
  rename(nominal_year = year) %>% 
  relocate(cell, .after= utm_n) %>% 
  rename(cell_id_30m = cell)

#write_csv(occ_dat_all_covs, "data/Camera_Data/master/ocp_onp_occ_dat_annual_covs_2_weeks_station_unit_30m_01-30-24.csv")


