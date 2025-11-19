#### Validate raster ####

# Author: Read Barbee

# Date:2025-11-11 

# Purpose: Validate raster
#Inputs: 
#1. Quantile-binned raster

#Outputs: 
#1. Validation plots and spearman rank correlations

################################ Libraries #################################
library(tidyverse)
library(terra)
library(sf)

###############################################################################

#1. Import data

###############################################################################

#binned raster. Update this to the layer of interest
binned <- rast("results/comparison_layers/ssf/simulation/ssf_sim_paths_binned_counts_200000p_4380s_both_sides_I5_30m_uncapped_10-31-25.tif")

#set levels explicitly if needed
levels(binned) <- 1:10

#test gps locations
locs <- read_csv("data/gps_data/06_test_data/test_dat_full_er_and_amt_rejects_2-20-24.csv")

#########################################################################
##
##  2. External validation with GPS locations
##
##########################################################################

locs <- locs %>% filter(animal_id!="Cato")

eval_res <- locs %>% st_as_sf(coords = c("utm_e", "utm_n"), crs = 5070)

names(binned) <- "binned"

#extract binned predicted probability of use values for each used location
loc_preds <- terra::extract(binned, eval_res, bind = T) |> 
  as_tibble() |> 
  filter(!is.na(binned)) |> 
  mutate(binned = as.factor(binned))

loc_preds2 <- loc_preds %>% 
  complete(binned, fill = list(perc = 0)) %>%        
  group_by(binned) %>% 
  count() %>% 
  mutate(perc = (n/nrow(loc_preds))) %>% 
  ungroup()

#count points in each bin by demography
loc_preds_dem <- loc_preds %>%
  mutate(dem_class = paste0(sex, "_", dispersal_status), .before = sex) %>%
  count(binned, dem_class) %>%
  group_by(dem_class) %>%
  mutate(
    total = sum(n),
    perc = n / total
  ) %>%
  ungroup() %>%
  mutate(dem_class = fct_recode(dem_class,
                                "Female Disperser" = "Female_disperser",
                                "Female Resident" = "Female_resident",
                                "Male Disperser" = "Male_disperser",
                                "Male Resident" = "Male_resident"))

#calculatae spearman correlations by demography
corr_labels <- loc_preds_dem %>%
  group_by(dem_class) %>%
  summarise(corr = cor(as.numeric(binned), perc, method = "spearman"), .groups = "drop") %>%
  mutate(label = paste0("r = ", round(corr, 2)))


#plot proportion of test points in each bin. 
ggplot(data = loc_preds2) +
  geom_col(aes(x = binned, y = perc, fill = binned)) +
  geom_text(
    aes(x = binned, y = perc, label = scales::percent(perc, accuracy = 0.01)),
    position = position_dodge(width = 1),
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_fill_manual(values = viridis::magma(10),
                    na.value = NA,
                    guide = guide_legend(reverse = FALSE),
                    na.translate = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = "iSSF Class", y = "Percentage of Locations") +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 16))

#ggsave("ssf_sim_100m_resample_ext_val_bar_11-11-25.png", width = 7, height = 5, units = "in")


 n_bins <- length(unique(loc_preds))

#calculate pearson correlation between the bin number and the proportion of used locations in each bin
cor_cv_res <- cor.test(x = as.numeric(loc_preds2$binned), y = loc_preds2$perc, method = "spearman", exact = FALSE)$estimate

cor_cv_res


#########################################################################
##
##  3. Ggplot of binned raster
##
##########################################################################

ggplot()+
  tidyterra::geom_spatraster(data=binned, mapping=aes(), maxcell = 700000) +
  scale_fill_manual(values = viridis::magma(10), na.value = NA, guide = guide_legend(reverse = FALSE), na.translate=FALSE) +
  coord_sf(xlim = c(-124.8, -121),  ylim = c(45.5, 48.8), crs = 4326)


#########################################################################
##
##  4. External Individual Validataion
##
##########################################################################

ext_locs <- locs %>% st_as_sf(coords = c("utm_e", "utm_n"), crs = 5070)

indiv_names <- ext_locs %>% distinct(animal_id) %>% pull(animal_id)

#extract percentages of points in each bin for each individual
indiv_percs <- list()
for(i in 1:length(indiv_names)){
  
  indiv <- indiv_names[i]
  
  eval_indiv <- eval_res %>% 
    filter(animal_id == indiv)
  
  indiv_percs[[i]] <- terra::extract(binned, eval_indiv)[,2] %>% 
    as.numeric() %>% 
    na.omit() %>% 
    as.factor() %>% 
    enframe() %>% 
    mutate(value = factor(value, levels = as.character(1:10))) %>% 
    group_by(value) %>% 
    count() %>% 
    ungroup() %>% 
    complete(value, fill = list(n=0), explicit = FALSE) %>%
    mutate(perc = (n/ nrow(eval_indiv))*100) %>% 
    ungroup() %>% 
    select(value, perc) %>% 
    rename(class=value,
           !!indiv := perc)
  
  print(paste0(i, "/", length(indiv_names)))
}

#combine list into single dataframe
indiv_perc_tab <- reduce(indiv_percs, function(x, y) left_join(x, y, by = "class"))

#format for ggplot
indiv_perc_gg <- indiv_perc_tab %>% 
  pivot_longer(-class, names_to = "animal_id", values_to = "perc") %>% 
  left_join(ext_locs %>% 
              as.data.frame() %>% 
              distinct(animal_id, .keep_all=T) %>% 
              select(animal_id, sex, dispersal_status), by="animal_id") %>% 
  relocate(c(sex, dispersal_status), .after=animal_id) %>% 
  arrange(animal_id, class) %>% 
  mutate(dispersal_status = str_to_title(dispersal_status))

#calcualte pop levcel stats for points and error bars
group_stats <- indiv_perc_tab %>% 
  group_by(class) %>% 
  summarize(quant_025 = quantile(c_across(everything()), 0.025),
            mean = mean(c_across(everything())),
            quant_975 = quantile(c_across(everything()), 0.975))


## Plot all individuals ##
ggplot() +
  geom_line(data = indiv_perc_gg, aes(x = class, y=perc, group = animal_id, col = animal_id)) + 
  geom_point(data = group_stats, aes(x = class, y = mean)) +
  geom_errorbar(data = group_stats, aes(x =class, ymin = quant_025, ymax = quant_975, width = 0.2)) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(x = "Relative Current Density Class", y = "Percentage of Locations") +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 16))

#plotly::ggplotly(plot)

#ggsave("ssf_sim_100m_resample_ext_val_indiv_95_ci_11-11-25.png", width = 7, height = 5, units = "in")

## Facet by sex and dispersal_status ##
ggplot(data = indiv_perc_gg) +
  geom_line(aes(x = class, y=perc, group = animal_id, col = sex)) + 
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(x = "Relative Current Density Class", y = "Percentage of Locations") +
  theme_minimal() +
  theme(legend.position = "none",
        text = element_text(size = 16)) +
  facet_wrap(vars(sex, dispersal_status))

#ggsave("ssf_sim_100m_resample_ext_val_indiv_sex_disp_facet_11-11-25.png", width = 7, height = 5, units = "in")

## Facet by sex and dispersal_status (Bar) ##
ggplot(data = loc_preds_dem) +
  geom_col(aes(x = binned, y = perc, fill = binned)) +
  geom_text(
    aes(x = binned, y = perc, label = scales::percent(perc, accuracy = 0.01)),
    position = position_dodge(width = 1),
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_fill_manual(values = viridis::magma(10),
                    na.value = NA,
                    guide = guide_legend(reverse = FALSE),
                    na.translate = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Relative Current Density Class", y = "Percentage of Locations") +
  theme_minimal() +
  facet_wrap(vars(dem_class), scales = "free_y") +
  geom_text(
    data = corr_labels,
    aes(x = -Inf, y = Inf, label = label),   # use panel-relative corners
    hjust = -0.3, vjust = 1.7,               # nudge inward from the corner
    size = 5,
    fontface = "bold"
  ) +
  theme(
    legend.position = "none",
    text = element_text(size = 16),
    strip.background = element_rect(fill = "grey85", color = NA)
  )



#ggsave("ssf_sim_100m_resample_ext_val_sex_disp_facet_bar_11-11-25.png", width = 12, height = 7, units = "in")

