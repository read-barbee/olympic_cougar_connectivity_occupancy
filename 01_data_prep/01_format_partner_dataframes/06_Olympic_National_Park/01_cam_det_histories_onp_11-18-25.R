#### Olympic National Park Detection History Formatting ####

# Author: Read Barbee

# Date:2023-09-11 
#Last updated: 2025-11-18

# Purpose: Format Olympic National Park data

#updated so that unknown bait, snare and camera days are treated as the first days of an interval

################################ Libraries #################################
library(tidyverse)
library(janitor)
library(camtrapR)
library(terra)
library(sf)


################################ Helper functions #################################

#Function to merge images containing cougars that are fewer than 15 min apart
merge_events <- function(df) {
  df %>%
    arrange(station_id, date) %>%
    group_by(station_id) %>%
    mutate(time_diff = c(0, diff(date))) %>%
    mutate(grp = cumsum(time_diff >= 900)) %>%
    group_by(station_id,grp) %>%
    summarize(
      min_time = min(date),
      max_time = max(date),
      image_count = n()
    ) %>%
    mutate(date = date(min_time), .after=grp) %>% 
    ungroup() 
}


#test_dat <- dat %>% filter(station_id=="603_r1_s1_2013")

#function to combine visit periods into single row for each station_year
format_station <- function(station_dat, column) {
  name <- as.name(column)
  
  # 1. create int_start/int_end and raw problem intervals
  round_1 <- station_dat %>%
    arrange(visit_date) %>%
    mutate(
      problem = (interval != !!name),
      .after = camera_days_good
    ) %>%
    mutate(
      int_start = visit_date - days(interval),
      .before = visit_date
    ) %>%
    rename(int_end = visit_date) %>%
    mutate(
      problem_start = if_else(problem, int_start + days(!!name), as.Date(NA)),
      problem_end   = if_else(problem, int_end, as.Date(NA))
    )
  
  # 2. extract only actual problems and merge touching intervals per station
  merged_problems <- round_1 %>%
    filter(!is.na(problem_start)) %>%                    # only problem rows
    arrange(station_id, problem_start, problem_end) %>%
    group_by(station_id) %>%
    # mark start of a new group when current start != previous end
    mutate(
      new_group = if_else(row_number() == 1L,
                          TRUE,
                          ! (problem_start == lag(problem_end)) | is.na(lag(problem_end))
      ),
      grp = cumsum(new_group)
    ) %>%
    group_by(station_id, grp) %>%
    summarize(
      problem_start = min(problem_start, na.rm = TRUE),
      problem_end   = max(problem_end, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(station_id, problem_start) %>%
    group_by(station_id) %>%
    mutate(visit_num = row_number()) %>%   # now sized per-station correctly
    ungroup()
  
  # 3. pivot merged problem intervals wider so they become problem_start_1..N / problem_end_1..N
  wide_problems <- merged_problems %>%
    select(station_id, visit_num, problem_start, problem_end) %>%
    pivot_wider(names_from = visit_num,
                names_sep = "_",
                values_from = c(problem_start, problem_end))
  
  # ensure columns for up to 4 intervals exist (fill with NA if missing)
  needed_cols <- c(
    paste0("problem_start_", 1:4),
    paste0("problem_end_", 1:4)
  )
  for (col in needed_cols) {
    if (!col %in% names(wide_problems)) wide_problems[[col]] <- as.Date(NA)
  }
  
  # 4. station-level summary (set_date, pull_date, sums)
  station_summary <- round_1 %>%
    group_by(station_id) %>%
    summarize(
      year = first(year),
      utm_e = first(utm_e),
      utm_n = first(utm_n),
      hex_id = first(hex_id),
      station_num = first(station_num),
      set_date = min(int_start, na.rm = TRUE),
      pull_date = max(int_end, na.rm = TRUE),
      problem_periods = sum(!is.na(problem_start)),
      camera_days_good = sum(camera_days_good, na.rm = TRUE),
      bait_days_good   = sum(bait_days_good, na.rm = TRUE),
      snare_days_good  = sum(snare_days_good, na.rm = TRUE),
      photo_count = sum(photo_count, na.rm = TRUE),
      cougar = sum(cougar, na.rm = TRUE),
      .groups = "drop"
    )
  
  # 5. left-join wide_problems onto station_summary so stations with 0 problems keep NA columns
  station_dat_formatted <- station_summary %>%
    left_join(wide_problems, by = "station_id") %>%
    # ensure ordering & consistent column names / types
    select(
      station_id, year, utm_e, utm_n, hex_id, station_num,
      set_date, pull_date, problem_periods,
      problem_start_1, problem_end_1,
      problem_start_2, problem_end_2,
      problem_start_3, problem_end_3,
      problem_start_4, problem_end_4,
      camera_days_good, bait_days_good, snare_days_good,
      photo_count, cougar
    ) %>%
    mutate_all(~ replace(., is.infinite(.), NA))
  
  return(station_dat_formatted)
}

#function to format yearly data by station_id
format_station_by_year <- function(year_dat, column){
  round_1 <- year_dat %>%  
    mutate(station_id = as.character(station_id)) %>% 
    mutate(station_id = as.factor(station_id))
  dat_split <- split(round_1, round_1$station_id)
  formatted <- dat_split %>% map(format_station, column)
  formatted <- bind_rows(formatted)
  return(formatted)
  }


prep_matrix <- function(dat, column){
  #split data into list elements by year to iterate over 
  dat_split <- split(dat, dat$year)
  
  #format each year by station_id
  dat_format <- dat_split %>% map(format_station_by_year, column)
  
  #bind the formatted list elements into a single dataframe
  dat_format <- bind_rows(dat_format)
  
  # Load your sf object with points for station locations
  sf_points <- dat_format %>% st_as_sf(coords=c("utm_e", "utm_n"), crs = 26910, remove=FALSE) %>% 
    st_transform(crs = 5070)
  
  # Extract cell numbers for each station location
  xy <- sf_points %>% st_coordinates()
  
  dat_format <- dat_format %>%
    mutate(cell_id = cellFromXY(temp, xy), .after = utm_n)
  
  return(dat_format)
}

prep_matrix_part2 <- function(part1){
  
 
  #format dataframe for captrapR::cameraOperation function 
  dat_format2 <- part1 %>% 
    rename(Problem1_from = problem_start_1,
           Problem1_to = problem_end_1,
           Problem2_from = problem_start_2,
           Problem2_to = problem_end_2,
           Problem3_from = problem_start_3,
           Problem3_to = problem_end_3,
           Problem4_from = problem_start_4,
           Problem4_to = problem_end_4,) %>% 
    select(station_id, cell_id, set_date, pull_date, Problem1_from:Problem4_to) %>% 
    mutate(across(c(set_date:Problem4_to), as.character))
  
  return(dat_format2)
}

#function to convert all values to be 0, 1, or NA
fix_camop <- function(col){
  col <- case_when(
    col < 0 ~ 0,
    col > 1 ~ 1,
    col > 0 & col < 1 ~ 1,
    .default = col
  )
}



#########################################################################
##
## 1. Import and format detection data 
##
##########################################################################

dat <- read_csv("data/Camera_Data/source/Olympic_National_Park/raw/ONP_fisher_grid_2013-2016_raw_formatted.csv") %>% 
  clean_names() %>% 
  select(-c(rep_id, study_incid, waypoint_type)) %>% 
  mutate(cougar = case_when(cougar >1 ~ 1,
                             .default = cougar),
         visit_date = mdy(visit_date)) %>%  #station_id = str_replace(station_id, coll("."), coll("_"))
  mutate(station_id = as.factor(station_id),
         station = paste0(hex_id, "_", station_num),
         camera_days_good = case_when(camera_days_good > interval ~ interval,
                                      .default = camera_days_good)) %>% 
  mutate(across(c(bait_days_good, snare_days_good), \(x) replace_na(x, 0))) %>% 
  mutate(across(camera_days_good:snare_days_good, \(x) case_when(x > interval ~ interval,
                                                                 .default = x))) %>% 
  select(station_id, hex_id, station_num, station, everything(), -rep)


# Load raster data
raster <- rast("data/spatial/raster/pred_stack_2023_occ_train_scaled_uncapped_11-10-25.tif")

temp <- raster[[1]]



#########################################################################
##
## 2. Summarize start and end dates for each year and output for later
##
##########################################################################

survey_periods <- dat %>% 
  group_by(year) %>% 
  summarize(min_date = min(visit_date), 
            max_date = max(visit_date))

#write_csv(survey_periods, "data/Camera_Data/Olympic_National_Park/onp_survey_periods_2013_2016.csv")


#########################################################################
##
## 3. Construct daily camera activity matrix from 2 week interval data
##
##########################################################################

#prep data
act_mat <- prep_matrix(dat, "camera_days_good")

act_mat2 <- prep_matrix_part2(act_mat) |> select(!contains("Problem4"))



#convert the dataframe into a daily actiity matrix
camop <- camtrapR::cameraOperation(CTtable = act_mat2,
                                   stationCol = "station_id",
                                   setupCol = "set_date",
                                   retrievalCol = "pull_date",
                                   writecsv = FALSE,
                                   hasProblems = TRUE,
                                   dateFormat = "ymd"
)


#fix negative and non-integer values using the above function. 
camop_fixed <- camop %>% as.data.frame() %>% 
  mutate(across(everything(), fix_camop)) %>% 
  as.matrix()


#plot camera operation matrix
#camtrapR:::camopPlot(camOp = camop_fixed, palette = "Heat", lattice = TRUE)


#rejoin columns dropped by camtrapR funtction
cols_to_join <- act_mat %>% select(station_id:station_num, camera_days_good, bait_days_good, snare_days_good)

cam_act_final <- camop_fixed  %>% as.data.frame() %>% rownames_to_column("station_id") %>% 
  left_join(cols_to_join, by = join_by(station_id)) %>%
  select(station_id, hex_id, station_num, year, utm_e, utm_n, cell_id, everything(), -c(camera_days_good, bait_days_good, snare_days_good)) 

#write_csv(cam_act_final, "data/Camera_Data/Olympic_National_Park/cam_act/onp_fisher_2013_2016_cam_act_10-11-23.csv")

act_mat_long <- cam_act_final  %>% 
  pivot_longer(cols= -c(station_id:cell_id), names_to = "date", values_to = "cam_status") %>% 
  mutate(date = ymd(date)) %>% 
  unite("station_id", c(hex_id, station_num, year), sep = "_", remove = TRUE)

#########################################################################
##
## 4.  Construct daily bait matrix from 2 week interval data
##
##########################################################################

#prep data
bait_mat <- prep_matrix(dat, "bait_days_good")

bait_mat2 <- prep_matrix_part2(bait_mat)

#convert the dataframe into a daily actiity matrix
camop_bait <- camtrapR::cameraOperation(CTtable = bait_mat2,
                                   stationCol = "station_id",
                                   setupCol = "set_date",
                                   retrievalCol = "pull_date",
                                   writecsv = FALSE,
                                   hasProblems = TRUE,
                                   dateFormat = "ymd"
)


#fix negative and non-integer values using the above function. 
camop_bait_fixed <- camop_bait %>% as.data.frame() %>% 
  mutate(across(everything(), fix_camop)) %>% 
  as.matrix()

#rejoin columns dropped by camtrapR funtction
cols_to_join_bait <- bait_mat %>% select(station_id:station_num, bait_days_good, snare_days_good)

bait_mat_final <- camop_bait_fixed  %>% as.data.frame() %>% rownames_to_column("station_id") %>% 
  left_join(cols_to_join_bait, by = join_by(station_id)) %>%
  select(station_id, hex_id, station_num, year, utm_e, utm_n, cell_id, everything(), -c(bait_days_good, snare_days_good))


#write_csv(bait_mat_final, "data/Camera_Data/Olympic_National_Park/cam_act/onp_fisher_2013_2016_bait_mat_10-11-23.csv")

bait_mat_long <- bait_mat_final  %>% 
  pivot_longer(cols= -c(station_id:cell_id), names_to = "date", values_to = "bait_status") %>% 
  mutate(date = ymd(date)) %>% 
  unite("station_id", c(hex_id, station_num, year), sep = "_", remove = TRUE) %>% 
  select(station_id, date, bait_status)

#########################################################################
##
## 5.  Construct daily snare matrix from 2 week interval data
##
##########################################################################

#prep data
snare_mat <- prep_matrix(dat, "snare_days_good")

snare_mat2 <- prep_matrix_part2(snare_mat) |> select(!contains("Problem4"))

#convert the dataframe into a daily actiity matrix
camop_snare <- camtrapR::cameraOperation(CTtable = snare_mat2,
                                        stationCol = "station_id",
                                        setupCol = "set_date",
                                        retrievalCol = "pull_date",
                                        writecsv = FALSE,
                                        hasProblems = TRUE,
                                        dateFormat = "ymd"
)


#fix negative and non-integer values using the above function. 
camop_snare_fixed <- camop_snare %>% as.data.frame() %>% 
  mutate(across(everything(), fix_camop)) %>% 
  as.matrix()

#rejoin columns dropped by camtrapR funtction
cols_to_join_snare <- snare_mat %>% select(station_id:station_num, bait_days_good, snare_days_good)

snare_mat_final <- camop_snare_fixed  %>% as.data.frame() %>% rownames_to_column("station_id") %>% 
  left_join(cols_to_join_snare, by = join_by(station_id)) %>%
  select(station_id, hex_id, station_num, year, utm_e, utm_n, cell_id, everything(), -c(bait_days_good, snare_days_good))


#write_csv(snare_mat_final, "data/Camera_Data/Olympic_National_Park/cam_act/onp_fisher_2013_2016_snare_mat_10-11-23.csv")

snare_mat_long <- snare_mat_final  %>% 
  pivot_longer(cols= -c(station_id:cell_id), names_to = "date", values_to = "snare_status") %>% 
  mutate(date = ymd(date)) %>% 
  unite("station_id", c(hex_id, station_num, year), sep = "_", remove = TRUE) %>% 
  select(station_id, date, snare_status)



#########################################################################
##
## 6. Import and format species detections
##
##########################################################################

species_det <- read_csv("data/Camera_Data/source/Olympic_National_Park/raw/raw/onp_species_det_2013_2016.csv") %>% 
  clean_names()

species_det2 <- species_det %>% 
  rename(year = rep_year) %>% 
  unite("station_id", c(hex_id, station_num, year), sep = "_", remove = FALSE) %>% 
  select(station_id, start_date, species) %>% 
  mutate(start_date = mdy(start_date)) %>% 
  rename(date = start_date)

cougar_det <- species_det2 %>% filter(species == "Cougar")

#########################################################################
##
## 7. Generate count of independent cougar detections for each day at each camera station
##
##########################################################################

cougar_counts <- cougar_det %>% 
  merge_events() %>% 
  group_by(station_id, date) %>% 
  count() %>% 
  ungroup()

#########################################################################
##
## 8. Join cougar detection counts to activity history by station name and date
##
##########################################################################

#make long form detection history
#cam_status: NA = not deployed; 0 = deployed and inactive, 1 = deployed and active
#effort: 0 = undeployed/inactive, 1 = deployed and active, 2 = multiple cameras deployed and active

#long form det history
det_hist_full <- act_mat_long %>% 
  mutate(effort = case_when(is.na(cam_status)==T ~ 0,
                            .default = cam_status), .before = cam_status) %>%
  left_join(cougar_counts, join_by(station_id, date)) %>% 
  left_join(bait_mat_long, join_by(station_id, date)) %>% 
  left_join(snare_mat_long, join_by(station_id, date)) %>% 
  mutate(cougar_detections_count = case_when(is.na(n)==F ~ n,
                                             cam_status > 0 & is.na(n)==T ~ 0,
                                             is.na(cam_status)==T ~ NA)) %>%
  mutate(cougar_detections_binary = case_when(cougar_detections_count>=1 ~ 1,
                                              .default = cougar_detections_count)) %>% 
  select(station_id:cell_id, date, effort, cam_status, bait_status, snare_status, cougar_detections_count, cougar_detections_binary)


det_hist_corrected <- det_hist_full %>% 
  mutate(cam_status = case_when(cougar_detections_binary > 0 ~ 1,
                                .default = cam_status)) %>% 
  mutate(grid_id = "ONP", .before = station_id)
 

#########################################################################
##
## 9. Create binary and count detection histories and export
##
##########################################################################

det_hist_binary <- det_hist_full %>% 
  select(-c(cougar_detections_count, effort, cam_status)) %>% 
  pivot_wider(names_from = date, values_from = cougar_detections_binary) %>% 
  mutate(grid_id = "ONP", .before=station_id)


det_hist_counts <- det_hist_full %>% 
  select(-c(cougar_detections_binary, effort, cam_status)) %>% 
  pivot_wider(names_from = date, values_from = cougar_detections_count) %>% 
  mutate(grid_id = "ONP", .before=station_id)

effort_matrix <- det_hist_full %>% 
  select(-c(cougar_detections_binary, cougar_detections_count, cam_status)) %>% 
  pivot_wider(names_from = date, values_from = effort) %>% 
  mutate(grid_id = "ONP", .before=station_id)



# write_csv(det_hist_binary, "data/Camera_Data/Olympic_National_Park/onp_fisher_2013_2016_det_hist.csv")
# write_csv(det_hist_counts, "data/Camera_Data/Olympic_National_Park/onp_fisher_2013_2016_det_hist_counts.csv")
#write_csv(det_hist_corrected, "data/Camera_Data/Olympic_National_Park/onp_fisher_2013_2016_det_hist_long_10-13-23.csv")










