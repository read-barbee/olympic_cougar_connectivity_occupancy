#### Compare occupancy ssf correlation in human-dominated vs non-human-dominated landscapes ####

# Author: Read Barbee

# Date: 2026-07-08

# Project: Olympic Cougar Connectivity

# Purpose: Compare occupancy ssf correlation in human-dominated vs non-human-dominated landscapes

# Inputs:
# 1. 1km correlation raster for ssf vs occupancy model
# 2. Human-population mask raster

# Outputs:
# 1. Correlation summary statistics for human-dominated vs non-human-dominated landscapes

# Actions:
# 1. Import both inputs into R
# 2. Summarize distributions of correlations in human-dominated vs non-human-dominated landscapes

# Notes:

################################ Libraries #################################
library(tidyverse)
library(terra)
library(flextable)
library(patchwork)

################################ Parameters #################################

corr_raster_path <- "03_results/comparison_layers/local_correlation_layers/ssf_sim_occu_cs_local_1km_cor_5-28-26.tif"

human_mask_path <- "01_data/03_spatial/raster/human_pop_mask_0.9_quant_6.tif"

set.seed(7777)

################################ Operations #################################
### 1. Import data ##############################################################
corr_rast <- rast(corr_raster_path)
names(corr_rast) <- "corr"

human_mask <- rast(human_mask_path)

### 2. Resample human population mask to match correlation raster ##############################################################

# Take the max value of any human population mask pixel that overlaps with a correlation raster pixel. This ensures that if any part of a correlation raster pixel is human-dominated, it will be classified as human-dominated.
human_mask_r <- resample(human_mask, corr_rast, method = "max")


# veify that geometries match
compareGeom(corr_rast, human_mask_r, stopOnError = TRUE)

### 3. Isolate correlation pixels by human mask value ##############################################################

h_corr <- terra::mask(corr_rast, human_mask_r, maskvalues = 0)

nh_corr <- terra::mask(corr_rast, human_mask_r, maskvalues = 1)

### 4. Extract summary statistics ##############################################################

human_stats <- terra::global(
  h_corr,
  fun = function(x) {
    c(
      mean = mean(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      q025 = quantile(x, probs = 0.025, na.rm = TRUE) |> as.numeric(),
      q975 = quantile(x, probs = 0.975, na.rm = TRUE) |> as.numeric()
    )
  }
)

nonhuman_stats <- terra::global(
  nh_corr,
  fun = function(x) {
    c(
      mean = mean(x, na.rm = TRUE),
      median = median(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      q025 = quantile(x, probs = 0.025, na.rm = TRUE) |> as.numeric(),
      q975 = quantile(x, probs = 0.975, na.rm = TRUE) |> as.numeric()
    )
  }
)

### 5. Make summary table ##############################################################

summary_table <- rbind(
  human_stats |> as.data.frame() |> mutate(landscape = "Human-dominated"),
  nonhuman_stats |> as.data.frame() |> mutate(landscape = "Non-human-dominated")
) |>
  select(landscape, everything()) |>
  flextable() |>
  set_header_labels(
    landscape = "Landscape Type",
    mean = "Mean",
    median = "Median",
    sd = "Standard Deviation",
    q025 = "2.5% Quantile",
    q975 = "97.5% Quantile"
  ) |>
  colformat_double(digits = 2) |>
  autofit()

### 6. Sample distributions for plotting ##############################################################

# Sample values from distributions for each category
hv <- terra::spatSample(
  h_corr,
  size = 2e5,
  xy = TRUE,
  na.rm = TRUE
)

nv <- terra::spatSample(
  nh_corr,
  size = 2e5,
  xy = TRUE,
  na.rm = TRUE
)

# Bind samples into a dataframe for plotting
plot_df <- bind_rows(
  hv |> mutate(landscape = "Human-dominated"),
  nv |> mutate(landscape = "Non-human-dominated")
)

# Remove NA values and convert landscape to factor
plot_df2 <- plot_df |>
  filter(!is.na(corr), !is.na(landscape)) |>
  mutate(
    landscape = factor(
      landscape,
      levels = c("Human-dominated", "Non-human-dominated")
    )
  )

# Create summary dataframe for plotting median values and counts
sum_df <- plot_df2 |>
  group_by(landscape) |>
  summarise(
    n = n(),
    med = round(median(corr), 2),
    .groups = "drop"
  ) |>
  mutate(
    label = paste0("median = ", round(med, 3)) #, "\nn = ", n)
  )

# Determine y-axis range for plotting
y_rng <- range(plot_df2$corr, na.rm = TRUE)

# Add y-axis positions for labels in the violin plot and ECDF plot
sum_df <- sum_df |>
  mutate(
    y_left = y_rng[2] + 0.06 * diff(y_rng),
    y_ecdf = c(0.92, 0.82)
  )


### 7. Generate summary plot ##############################################################

# 1. Create a violin plot with overlaid boxplot for correlation values by landscape type
p_left <- ggplot(plot_df2, aes(x = landscape, y = corr, fill = landscape)) +
  geom_violin(trim = FALSE, alpha = 0.55, color = NA) +
  geom_boxplot(
    width = 0.12,
    outlier.size = 0.35,
    fill = "white",
    color = "grey20"
  ) +
  geom_label(
    data = sum_df,
    aes(x = landscape, y = y_left, label = label),
    inherit.aes = FALSE,
    label.size = 0,
    fill = NA,
    color = "black",
    size = 3
  ) +
  labs(x = NULL, y = "Correlation") +
  coord_cartesian(ylim = c(y_rng[1], y_rng[2] + 0.16 * diff(y_rng))) +
  theme_classic() +
  theme(legend.position = "none")

# 2. Create an empirical cumulative distribution function (ECDF) plot for correlation values by landscape type
p_right <- ggplot(plot_df2, aes(x = corr, color = landscape)) +
  stat_ecdf(linewidth = 1) +
  geom_vline(
    data = sum_df,
    aes(xintercept = med, color = landscape),
    linetype = "dashed",
    linewidth = 0.5,
    inherit.aes = FALSE
  ) +
  geom_label(
    data = sum_df,
    aes(x = med - 0.03, y = y_ecdf + 0.1, label = label),
    inherit.aes = FALSE,
    label.size = 0,
    fill = NA,
    color = "black",
    size = 3
  ) +
  labs(
    x = "Correlation",
    y = "Empirical Cumulative Distribution Function (ECDF)",
    color = "Human disturbance category"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_classic() +
  theme(legend.position = "right")

# 3. Combine the violin plot and ECDF plot into a single figure using patchwork
main_plot <- p_left + p_right


### 8. Compute Moran's I to confirm the presence of spatial autocorrelation ##############################################################

# Calcualte Moran's I to test for spatial autocorrelation in the correlation values for each landscape type.
#  - This is important because if there is significant spatial autocorrelation, it may violate the assumption of independence in subsequent statistical tests.

# 1. overall mean
mu <- terra::global(corr_rast, "mean", na.rm = TRUE)[1, 1]

# 2. deviations from the mean
x <- corr_rast - mu

# 3. 3x3 queen kernel (exclude center)
kernel <- matrix(1, 3, 3)
kernel[2, 2] <- 0

# 4. sum of neighbor deviations for each cell (streamed)
neigh_sum <- terra::focal(x, w = kernel, fun = "sum", na.rm = TRUE)

# 5. numerator and denominator (streamed globals)
num <- terra::global(x * neigh_sum, "sum", na.rm = TRUE)[1, 1]
den <- terra::global(x * x, "sum", na.rm = TRUE)[1, 1]

# 6. total weight W = sum of neighbor counts across cells
ones <- (!is.na(corr_rast)) * 1
neigh_counts <- terra::focal(ones, w = kernel, fun = "sum", na.rm = TRUE)
W <- terra::global(neigh_counts, "sum", na.rm = TRUE)[1, 1]

# 7. number of non-NA cells
n <- terra::global(ones, "sum", na.rm = TRUE)[1, 1]

# 8. Moran's I
I <- (n / W) * (num / den)
I

# I = 0.86, indicating positive spatial autocorrelation. calculating a p-value here is not necessary and too computationally expensive. The correlation is likely significant given the high value of I.

### 9. Test for statistical difference in correlation between areas ##############################################################

# 1. Basic Wilcox (nonparametric) test: answers the question "Are the distributions of correlation values different between human-dominated and non-human-dominated landscapes?"
wilcox_res <- wilcox.test(corr ~ landscape, data = plot_df)

# 2. Bootstrap difference in medians (CI): calculate point estimate and 95% CI for the difference in medians between human-dominated and non-human-dominated landscapes assuming independent observations
#    - resamples data with replacement to generate a distribution of median differences, then calculates the 2.5th, 50th, and 97.5th percentiles of that distribution to form a confidence interval for the difference in medians.
h_vals <- plot_df$corr[plot_df$landscape == "Human-dominated"]
n_vals <- plot_df$corr[plot_df$landscape == "Non-human-dominated"]

b <- replicate(2000, {
  median(sample(h_vals, replace = TRUE)) -
    median(sample(n_vals, replace = TRUE))
})

boot_obs <- median(h_vals) - median(n_vals)
boot_ci <- quantile(b, c(0.025, 0.975))

bootstrap_results <- tibble(
  Estimate = boot_obs,
  `CI lower` = boot_ci[1],
  `CI upper` = boot_ci[2]
)


# 3. Permutation test:
#    - tests the null hypothesis that the two distributions are the same by randomly permuting the labels of the observations and calculating the difference in medians for each permutation.
#    - the p-value is the proportion of permutations where the absolute difference in medians is greater than or equal to the observed difference in medians.

obs_perm <- median(plot_df$corr[plot_df$landscape == "Human-dominated"]) -
  median(plot_df$corr[plot_df$landscape == "Non-human-dominated"])
perm <- replicate(10000, {
  lab <- sample(plot_df$landscape)
  median(plot_df$corr[lab == "Human-dominated"]) -
    median(plot_df$corr[lab == "Non-human-dominated"])
})

perm_p <- (sum(abs(perm) >= abs(obs_perm)) + 1) / (length(perm) + 1)

### 10. Create summary table of results ##############################################################

results_tbl <- tibble(
  Effect = boot_obs,
  `95% CI (low)` = boot_ci[1],
  `95% CI (high)` = boot_ci[2],
  `Wilcoxon test statistic` = wilcox_res$statistic,
  `Wilcoxon p-value` = wilcox_res$p.value,
  `Permutation p-value` = perm_p
) |>
  mutate(
    `Wilcoxon test statistic` = formatC(
      as.numeric(`Wilcoxon test statistic`),
      format = "e",
      digits = 2
    ),
    `Wilcoxon p-value` = format.pval(`Wilcoxon p-value`, digits = 3),
    `Permutation p-value` = formatC(
      as.numeric(`Permutation p-value`),
      format = "e",
      digits = 2
    )
  )


summ_tab <- flextable(results_tbl) |>
  colformat_double(digits = 4) |>
  autofit()


### 11. Export ##############################################################

ggsave(
  plot = main_plot,
  filename = "03_results/tables_and_figures/figures/chapter_2/ssf_vs_occu_correlation_human_vs_nonhuman_areas.png",
  width = 10,
  height = 5,
  dpi = 300
)

save_as_docx(
  summary_table,
  summ_tab,
  path = "03_results/tables_and_figures/tables/ssf_vs_occu_correlation_human_vs_nonhuman_areas.docx"
)


### 12. Additional plots ##############################################################
# Plot: overlaid density + median lines
ggplot(plot_df, aes(x = corr, fill = landscape)) +
  geom_density(alpha = 0.5) +
  geom_vline(
    data = plot_df |>
      group_by(landscape) |>
      summarise(median_corr = median(corr)),
    aes(xintercept = median_corr, color = landscape),
    linetype = "dashed",
    linewidth = 1
  ) +
  scale_fill_manual(
    values = c("Human-dominated" = "#E69F00", "Non-human-dominated" = "#56B4E9")
  ) +
  scale_color_manual(
    values = c("Human-dominated" = "#E69F00", "Non-human-dominated" = "#56B4E9")
  ) +
  labs(
    title = "Distribution of SSF vs Occupancy Correlation by Landscape Type",
    x = "Correlation Coefficient",
    y = "Density",
    fill = "Landscape Type",
    color = "Median Line"
  ) +
  theme_minimal()


# Plot: Empirical Cumulative Distribution Function (ECDF) (useful when tails differ)
ggplot(plot_df, aes(x = corr, color = landscape)) +
  stat_ecdf(size = 1) +
  scale_color_manual(
    values = c("Human-dominated" = "#E69F00", "Non-human-dominated" = "#56B4E9")
  ) +
  labs(
    title = "ECDF of SSF vs Occupancy Correlation by Landscape Type",
    x = "Correlation Coefficient",
    y = "Empirical Cumulative Distribution Function",
    color = "Landscape Type"
  ) +
  theme_minimal()


# violin + narrow boxplot for summary
ggplot(plot_df, aes(x = landscape, y = corr, fill = landscape)) +
  geom_violin(alpha = 0.5) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_fill_manual(
    values = c("Human-dominated" = "#E69F00", "Non-human-dominated" = "#56B4E9")
  ) +
  labs(
    title = "Distribution of SSF vs Occupancy Correlation by Landscape Type",
    x = "Landscape Type",
    y = "Correlation Coefficient",
    fill = "Landscape Type"
  ) +
  theme_minimal()


### 13. Spatial bootstrap: Doesn't change results at block size of 5 or 10 ##############################################################
# Spatial bootstrap
block_size <- 10 # in raster cell units; tune based on your autocorrelation range

block_df <- plot_df %>%
  mutate(
    block_x = floor(x / block_size),
    block_y = floor(y / block_size),
    block_id = paste(block_x, block_y, sep = "_")
  )

# precompute block -> row indices per group, once
h_blocks <- split(
  which(block_df$landscape == "Human-dominated"),
  block_df$block_id[block_df$landscape == "Human-dominated"]
)
n_blocks <- split(
  which(block_df$landscape == "Non-human-dominated"),
  block_df$block_id[block_df$landscape == "Non-human-dominated"]
)

h_block_ids <- names(h_blocks)
n_block_ids <- names(n_blocks)


b <- replicate(2000, {
  # resample block IDs with replacement, same number of blocks as original
  h_samp_blocks <- sample(h_block_ids, length(h_block_ids), replace = TRUE)
  n_samp_blocks <- sample(n_block_ids, length(n_block_ids), replace = TRUE)

  # pull all pixel values within the resampled blocks
  h_idx <- unlist(h_blocks[h_samp_blocks], use.names = FALSE)
  n_idx <- unlist(n_blocks[n_samp_blocks], use.names = FALSE)

  median(plot_df$corr[h_idx]) - median(plot_df$corr[n_idx])
})

boot_obs <- median(h_vals) - median(n_vals)
boot_ci <- quantile(b, c(0.025, 0.975))

bootstrap_results <- tibble(
  Estimate = boot_obs,
  `CI lower` = boot_ci[1],
  `CI upper` = boot_ci[2]
)
