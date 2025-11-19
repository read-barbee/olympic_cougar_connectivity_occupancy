#### K-fold cross-validation function integrated####

# Author: Read Barbee

# Date:2024-03-04
#last updated: 2024-03-04

# Purpose:

#1. Partition the dataset into training and testing sets
#2. Fit model to training data
#3. Project predictions from the trained model to a raster surface (newdata=covariate layers)
#4. Bin predictions into 10 quantiles
#5. Make predictions usting the test data. (predicting whether each location in the test set will be used or unused based on the underlying covariate values)

# system.time(test <- k_fold_tmb(dat=steps_scaled, form =form, cov_stack=cov_stack_scaled, n_folds=5))

#INCOMPLETE!!! A K FOLD FUNCTION ALREADY EXISTS IN UBMS ####

k_fold_occu <- function (dat, form, cov_stack, n_folds, plots=FALSE, seed=NULL) {
  
  #libraries
  library(tidyverse)
  library(ubms)
  library(terra)
  library(sf)
  
  if(is.null(seed)==FALSE){
    set.seed(seed)
  }

  #Randomly assign each individual to one of n groups
  nested <- dat %>% nest_by(station_name)
  n <- ceiling(nrow(nested)/n_folds)
  group <- c(replicate(n, sample(1:n_folds, n_folds, replace = F)))
  group <- group[c(1:nrow(nested))]
  nested$group <- group
  trn.tst <- nested %>% unnest(cols=c(data)) %>% ungroup()
  
  # Initialize data storage objects
  cv_mat <- matrix(NA, ncol = n_folds, nrow = 1)
  plots_list <- list()
  
  #Run the k-fold CV
  for (i in 1:n_folds) {
    #partition training and test sets by group
    train <- dplyr::filter(trn.tst, group != i)
    test <- dplyr::filter(trn.tst, group == i)
    
    nsite <- nrow(train)
    y <- train %>% 
      dplyr::select(contains("detections")) %>% 
      as.matrix()
    
    eff <- train %>%
      dplyr::select(contains("cam_days")) %>%
      as.matrix()
    
    bait <- train %>%
      dplyr::select(contains("bait_days")) %>%
      as.matrix()
    
    snare <- train %>%
      dplyr::select(contains("snare_days")) %>%
      as.matrix()
    
    covs_scaled <- train %>% 
      select(station_name, year, onp_factor, elevation:dens_all_roads_annual)
    
    umf_stack <- unmarkedFrameOccu(y = y, 
                                   siteCovs = covs_scaled,
                                   obsCovs = list(eff = eff,
                                                  bait = bait,
                                                  snare = snare))
    
    # Fit the model to the subsetted training dataset:
    mod <- stan_occu(form, data=umf_stack, chains=3, iter=1500, cores = 3) #; beepr::beep('fanfare')
    
    #extract coefficient names and values from the fitted model
    mod_summ <- summary(mod, submodel="state") %>% 
      rownames_to_column("name") %>% 
      as_tibble() %>% 
      select(name, mean)
    
    intercept <- mod_summ %>% 
      filter(name=="(Intercept)") %>% 
      pull(mean)
    
    covs <- mod_summ %>% 
      filter(!(name %in% c("(Intercept)", "sigma [1|station_name]")))
    
    names <- covs %>% pull(name)
    
    names_linear <- names[str_detect(names, coll("2"))==FALSE]
   
    cov_stack_sel <- cov_stack[[names_linear]]
    
    #Generate predictions by multiplying each covariate layer by its coefficient estimate from the model
    pred <- list()
    for(j in 1:nrow(covs)){
      
      cf <- covs$mean[j]
      
      #names <- cov_names
      
      if(str_detect(names[j], coll("2")) == T){
        tmp_str1 <- str_remove(names[j], coll("I("))
        tmp_str2 <- str_remove(tmp_str1, coll("^2)"))
        pred[[j]] <- cov_stack_sel[[tmp_str2]]^2 * cf
      } else{
        pred[[j]] <- cov_stack_sel[[names[j]]] * cf #breaks when mean coeff is 0
        print(paste0(j, "/", nrow(covs)))
      }
    }
    
    predictions <- intercept + Reduce("+", pred) #sum layers together
    pred_vals <- terra::values(predictions) #convert raster to values for calculations
    preds_exp <- plogis(pred_vals) #backtransform predictions from logit to prob scale
    # x.min <- quantile(preds_exp, 0.025, na.rm = T) # omit the extremes
    # x.max <- quantile(preds_exp, 0.975, na.rm = T)
    # preds_exp[preds_exp > x.max] <- x.max
    # preds_exp[preds_exp < x.min] <- x.min
    # x.range <- x.max - x.min
    # predictions. <- (preds_exp - x.min)/x.range
    vals <- cov_stack_sel[[1]] %>% terra::setValues(preds_exp)
  
    breaks <- quantile(preds_exp, probs = 0:10/10, na.rm = T) #obtain 10 quantile values for preds
    breaks_j <- breaks + (seq_along(breaks) * .Machine$double.eps) #add jitter to breaks
    binned <- terra::classify(vals, rcl=as.vector(breaks_j)) #classify the map based on breaks
    
    nsite_test <- nrow(test)
    y_test <- test %>% 
      dplyr::select(contains("detections")) %>% 
      as.matrix()
    
    eff_test <- test %>%
      dplyr::select(contains("cam_days")) %>%
      as.matrix()
    
    bait_test <- test %>%
      dplyr::select(contains("bait_days")) %>%
      as.matrix()
    
    snare_test <- test %>%
      dplyr::select(contains("snare_days")) %>%
      as.matrix()
    
    covs_scaled_test <- test %>% 
      select(station_name, year, onp_factor, elevation:dens_all_roads_annual)
    
    umf_stack_test <- unmarkedFrameOccu(y = y_test, 
                                   siteCovs = covs_scaled_test,
                                   obsCovs = list(eff = eff_test,
                                                  bait = bait_test,
                                                  snare = snare_test))
    
    trial <- ubms::predict(mod, submodel = "state", newdata = umf_stack_test)
   
  #  #plot proportion of test points in each bin. Currently storing all of the same plot for some reason.
  #   if(plots==TRUE){
  #   plots_list[[i]] <-  ggplot() +
  #     geom_bar(aes(x=test_vals, y = after_stat(prop))) 
  #   }
  #   n_bins <- length(unique(test_vals))
  # 
  # #calculate spearman correlation between the bin number and the proportion of used locations in each bin
  #   cor_cv <- cor.test(x = 1:n_bins, y = as.numeric(table(test_vals))/(length(test_vals)/n_bins), method = "spearman", exact = FALSE)$estimate #y = num points in each bin / total num points / num bins
  #   cv_mat[i] <- cor_cv #save the rho value from each iteration to a matrix
  #   cor_cv
  #   print(paste0(i, "/", n_folds))
  # } # end k-fold cv loop
  # 
  # if(plots==TRUE){
  # return(c(cv_mat, plots_list))
  # } else { return(cv_mat)}
}

