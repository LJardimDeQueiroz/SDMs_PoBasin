###############################################################################
# RANDOM FORESTS - PRELIMINARY ANALYSES
# Presence-absence, multiple species, all years pooled, raster predictors
###############################################################################

#rm(list = ls())

###############################################################################
# 0) Packages
###############################################################################
{packages <- c(
  "tidyverse", "sf", "terra", "mapview", "htmlwidgets",
  "randomForest", "Boruta", "blockCV",
  "mltools", "caret", "pROC", "yardstick", "ecospat", "viridis",
  "pdp"
)

to_install <- packages[!packages %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)

invisible(lapply(packages, library, character.only = TRUE))

library(future)
library(furrr)
library(leaflet)
library(dplyr)
library(sf)
library(terra)
library(htmltools)
library(viridisLite)
future::plan(multisession, workers = 4)
}

###############################################################################
# 1) Settings
###############################################################################
{
dd <- "results/1_PA/2025_04_24"

dir.create(dd, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "snapped_raw_maps"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "pa_rf_cv"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "final_fit"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "var_importance"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "response_curves", "png"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "response_curves", "csv"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "rf_suitability", "tif"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "rf_suitability", "png"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "rf_suitability", "mapview"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "metadata"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(dd, "rf_suitability", "leaflet"), recursive = TRUE, showWarnings = FALSE)
}

min_pres_records <- 25

pa_points_file <- "data/fish012026/ch_it_fish_PA_Apr2026.csv"
po_basin_file  <- "data/po_basin.gpkg"

env_file <- rast("data/fish012026/env_predictors_38layers.tif")

######################################################
######################################################
# Check for duplicaded layers
dup_names <- unique(names(env_file)[duplicated(names(env_file))])
dup_names
    # dup_check <- lapply(dup_names, function(nm) {
    #   idx <- which(names(env_file) == nm)
    #   r1 <- env_file[[idx[1]]]
    #   r2 <- env_file[[idx[2]]]
    #   
    #   max_diff <- global(abs(r1 - r2), "max", na.rm = TRUE)[1,1]
    #   same_na <- global(is.na(r1) != is.na(r2), "sum", na.rm = TRUE)[1,1] == 0
    #   
    #   data.frame(variable = nm, max_diff = max_diff, same_na_pattern = same_na)
    # })
    # 
    # dup_check <- do.call(rbind, dup_check)
    # dup_check
    # 
    # # I'll remove the duplicates_
    # env_file2 <- env_file[[!duplicated(names(env_file))]]
    # nlyr(env_file2)
    # anyDuplicated(names(env_file2))
    # names(env_file2)
    # 
    # env_file <- env_file2

# plot(env_file[[c(1:15)]])
# plot(env_file[[c(16:25)]])

###############################################################################
###############################################################################
# Creating the new vegetation cover variables
years <- c(1992, 2000, 2020)

for (y in years) {
  
  # --- 1. Cropland (c10 + c20) ---
  crop_layers <- paste0(c("c10_y", "c20_y"), y)
  # Calculate pixel-wise sum
  cropland <- sum(env_file[[crop_layers]], na.rm = TRUE)
  # Force values to stay within [0, 1]
  env_file[[paste0("c_cropland_y", y)]] <- clamp(cropland, lower=0, upper=1)
  
  # --- 2. Total Forest (c60, c70, c80, c90) ---
  forest_layers <- paste0(c("c60_y", "c70_y", "c80_y", "c90_y"), y)
  forest <- sum(env_file[[forest_layers]], na.rm = TRUE)
  env_file[[paste0("c_total_veg_forest_y", y)]] <- clamp(forest, lower=0, upper=1)
  
  # --- 3. Open Vegetation (c120, c130, c150) ---
  open_layers <- paste0(c("c120_y", "c130_y", "c150_y"), y)
  open_veg <- sum(env_file[[open_layers]], na.rm = TRUE)
  env_file[[paste0("c_open_veg_y", y)]] <- clamp(open_veg, lower=0, upper=1)
  
  # --- 4. Flooded Vegetation (c180) ---
  # Simply extract the layer and rename it
  flooded_layers <- paste0("c180_y", y)
  env_file[[paste0("c_flooded_veg_y", y)]] <- env_file[[flooded_layers]]
  
  # --- 5. Urbanization (c180) ---
  # Simply extract the layer and rename it
  urbanization_layer <- paste0("c180_y", y)
  env_file[[paste0("c_urbanization_y", y)]] <- env_file[[urbanization_layer]]
}

# Verify the fix
summary(env_file$c_cropland_y2000)


###############################################################################
###############################################################################
# Some inspections
env_df <- as.data.frame(env_file, na.rm = TRUE)
summary(env_df)
sapply(env_df, class)
sapply(env_df, function(x) length(unique(x)))

# Suggestion for the natural vegetation:
# flooded vegetation: c160 + c180 <- c160 is not present in the area.
# total forest cover: c50 + c60 + c70 + c80 + c90
# open vegetation: c120 + c130 + c150

years <- c(1992, 2000, 2020)

for (y in years) {
  env_df[[paste0("c_flooded_veg_y", y)]] <-
    env_df[[paste0("c180_y", y)]]
  
  env_df[[paste0("c_total_veg_forest_y", y)]] <-
    # env_df[[paste0("c50_y", y)]] +
    env_df[[paste0("c60_y", y)]] +
    env_df[[paste0("c70_y", y)]] +
    env_df[[paste0("c80_y", y)]] +
    env_df[[paste0("c90_y", y)]]
  
  env_df[[paste0("c_open_veg_y", y)]] <-
    env_df[[paste0("c120_y", y)]] +
    env_df[[paste0("c130_y", y)]] +
    env_df[[paste0("c150_y", y)]]
  
  env_df[[paste0("c_crop_y", y)]] <-
    env_df[[paste0("c10_y", y)]] +
    env_df[[paste0("c20_y", y)]] 
}

# Checking how the vegetation layears change through years.

# ----------------------------
# a. Select vegetation columns
# ----------------------------
veg_vars <- env_df %>%
  select(starts_with("c")) %>%
  colnames()

veg_vars
# ----------------------------
# b. Organize by vegetation layer
# ----------------------------
veg_info <- tibble(var = veg_vars) %>%
  mutate(
    # Extracts everything up until the "_y" year marker
    layer = str_extract(var, ".*(?=_y\\d{4})"),
    # Extracts exactly 4 digits at the end of the string
    year  = str_extract(var, "\\d{4}$")
  )

layers <- unique(veg_info$layer)

# Output folder
outdir <- "/Users/luizjardimdequeiroz/Library/CloudStorage/OneDrive-UniversitaetBern/02_Wyss_PoRiver/env_data/Environment90m/veg_cover_plots"
dir.create(outdir, showWarnings = FALSE)

# ----------------------------
# c. Function to make 3 plots per layer with status updates
# ----------------------------
plot_layer_pairs_hex <- function(layer_name, data, info, outdir, threshold = 0.05) {
  
  # Find variables for this specific layer
  vars_layer <- info %>%
    filter(layer == layer_name) %>%
    arrange(year)
  
  # Status update
  n_vars <- nrow(vars_layer)
  message(paste0("\n--- Processing Layer: [", layer_name, "] with ", n_vars, " years ---"))
  
  if (n_vars < 2) {
    message(paste0("  ! Skipping: Not enough years to compare for ", layer_name))
    return(NULL)
  }
  
  combs <- combn(vars_layer$var, 2, simplify = FALSE)
  pdf_path <- file.path(outdir, paste0(layer_name, "_hexbin_plots.pdf"))
  
  # Open PDF and ensure it closes even on error
  pdf(pdf_path, width = 7, height = 7)
  on.exit(if(!is.null(dev.list())) dev.off()) 
  
  for (i in seq_along(combs)) {
    pair <- combs[[i]]
    xvar <- pair[1]
    yvar <- pair[2]
    
    # Status for the specific pair
    message(paste0("  -> Plotting (", i, "/", length(combs), "): ", xvar, " vs ", yvar))
    
    df <- data %>%
      select(all_of(c(xvar, yvar))) %>%
      na.omit()
    
    # Calculate stats
    r_val <- cor(df[[xvar]], df[[yvar]], method = "pearson")
    unchanged <- mean(abs(df[[yvar]] - df[[xvar]]) < threshold)
    mean_abs_change <- mean(abs(df[[yvar]] - df[[xvar]]))
    
    # Print quick stats to console for monitoring
    message(paste0("     [Stats] r: ", round(r_val, 2), 
                   " | Unchanged: ", round(unchanged * 100, 1), "%",
                   " | N: ", nrow(df)))
    
    p <- ggplot(df, aes(x = .data[[xvar]], y = .data[[yvar]])) +
      geom_hex(bins = 35) +
      scale_fill_viridis_c(trans = "log10") +
      geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 1, color = "red") +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(
        title = paste(layer_name, ":", xvar, "vs", yvar),
        subtitle = paste0("Pearson r = ", round(r_val, 3), 
                          "\nUnchanged (diff < ", threshold, "): ", round(unchanged * 100, 2), "%"),
        caption = paste0("Mean Absolute Change: ", round(mean_abs_change, 4), 
                         " | n = ", format(nrow(df), big.mark=",")),
        x = xvar,
        y = yvar,
        fill = "Count (log10)"
      ) +
      theme_bw(base_size = 12)
    
    print(p)
  }
  
  message(paste0("  Done! PDF saved to: ", basename(pdf_path)))
}

# Run for all layers
walk(layers, plot_layer_pairs_hex, data = env_df, info = veg_info, outdir = outdir)

# ----------------------------
# d. Correlation matrix of all vegetation variables
# ----------------------------
veg_df <- env_df %>%
  select(all_of(veg_vars))

cor_mat <- cor(veg_df, use = "pairwise.complete.obs", method = "pearson")

# Save correlation matrix as CSV too
write.csv(cor_mat,
          file = file.path(outdir, "vegetation_correlation_matrix.csv"),
          row.names = TRUE)

# ----------------------------
# e. Heat map of correlation matrix
# ----------------------------
cor_long <- as.data.frame(as.table(cor_mat)) %>%
  rename(Var1 = Var1, Var2 = Var2, Correlation = Freq)

p_heat <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = Correlation)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  labs(
    title = "Correlation heat map of vegetation-cover variables",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid = element_blank()
  ) +
  coord_equal()

ggsave(
  filename = file.path(outdir, "vegetation_correlation_heatmap.pdf"),
  plot = p_heat,
  width = 10,
  height = 9
)

###############################################################################
###############################################################################
###############################################################################
# For the vegetation cover, I will use the layers from 2000, as most of the records are nearer to 2020.

# slope_grad_dw_cel_mean is stored as scaled by 10^6: divide by 1,000,000.
env_file[["slope_grad_dw_cel_mean_regular"]] <- env_file[["slope_grad_dw_cel_mean"]] / 1e6

# log accumulation_mean
env_file[["accumulation_mean_log"]] <- log1p(env_file[["accumulation_mean"]])
# plot(env_file[["slope_grad_dw_cel_mean_regular"]],(env_file[["accumulation_mean_log"]]))

vars <- c(
  # climate
  "bio01_1981_2010_observed_mean",
  "bio05_1981_2010_observed_mean",
  "bio06_1981_2010_observed_mean",

  # natural vegetation
  "c_total_veg_forest_y2000",
  "c_open_veg_y2000",
  "c_flooded_veg_y2000",
  
  # cropland
  "c_cropland_y2000",
  
  # urbanization
  "c_urbanization_y2000",
  
  # hydrology
  "accumulation_mean_log",
  "slope_grad_dw_cel_mean_regular",
  
  # connectivity
  "dci_asym"
)

temp_vars <- c(
  "bio01_1981_2010_observed_mean",
  "bio05_1981_2010_observed_mean",
  "bio06_1981_2010_observed_mean"
)

# subset variables
anthropogenic_vars <- c("dci_asym", 
                        "c_cropland_y2000",
                        "c_urbanization_y2000"
                        )

natural_vars <- setdiff(vars, anthropogenic_vars)


# convert the temperature variables RUN THIS!!!
env_file[[temp_vars]] <- env_file[[temp_vars]] * 0.1 - 273.15


###############################################################################
###############################################################################
# Settings
#1) Range size: contros teh spatial block size used in the sptial cross-validation. It dtermines how large the spatial blocks are when splitting PA records into folds. Larger values make training and testing data more spatial separated, which is usually more conservative. 
range_size <- 10000

#2) set of candidates values for the number of trees in the rf. 
ntree_grid <- c(250, 500, 1000)

#3)controls the candiates samplign intensity.
samp0_grid <- c(0.5, 1, 2)
seed_main  <- 123

###############################################################################
# 2) Helper functions
###############################################################################
#This function is finding the probability cutoff that gives the highest Matthews Correlation Coefficient (MCC) for a species distribution model. It is later used to convert predicted probabilities into presence/absence predictions.
max_mcc <- function(Pred, Sp.occ) {
  FUN <- function(thresh) {
    mltools::mcc(
      preds = as.numeric(Pred >= thresh),
      actuals = as.numeric(as.character(Sp.occ))
    )
  }
  threshold <- seq(from = 1, to = 100, length.out = 49) / 100
  out_mcc <- sapply(threshold, FUN)
  table <- data.frame(threshold, out_mcc)
  max.mcc <- max(table$out_mcc, na.rm = TRUE)
  max.threshold <- table$threshold[which.max(table$out_mcc)][1]
  list(table = table, max.mcc = max.mcc, max.threshold = max.threshold)
}

# This function fits a Random Forest model for presence–absence data: There are two extra steps built in:
# 1-it selects predictor variables with Boruta first
# 2- balances the training samples used by the forest
fit_rf_simple <- function(train_df, variables, ntree = 500, samp0 = 1, samp1 = 1) {
  train_df$PA <- factor(train_df$PA, levels = c(0, 1))
  
  boruta_out <- Boruta::Boruta(
    x = train_df[, variables, drop = FALSE],
    y = train_df$PA,
    ntree = ntree,
    doTrace = 0,
    maxRuns = 100
  )
  
  boruta_out <- Boruta::TentativeRoughFix(boruta_out)
  selected_vars <- names(boruta_out$finalDecision[boruta_out$finalDecision == "Confirmed"])
  
  if (length(selected_vars) == 0) {
    selected_vars <- variables
  }
  
  tab <- table(train_df$PA)
  prNum <- min(tab)
  spsize <- c("0" = ceiling(prNum * samp0), "1" = ceiling(prNum * samp1))
  
  rf <- randomForest::randomForest(
    x = train_df[, selected_vars, drop = FALSE],
    y = train_df$PA,
    ntree = ntree,
    sampsize = spsize,
    replace = TRUE
  )
  
  list(model = rf, selected_vars = selected_vars, ntree = ntree, samp0 = samp0)
}

# This function evaluates how well a fitted presence–absence Random Forest model performs on a test set.It takes the model predictions for one cross-validation fold and calculates several accuracy metrics under three different ways of converting probabilities into binary presence/absence predictions.
# Basically, it answers to this question: Given a trained Random Forest and a test dataset, how well does the model perform, and how do the results change depending on how I convert probabilities into presences and absences?
evaluate_pa_rf <- function(evaluation_data, model_object, fold_id, ntree, samp0) {
  observations <- as.factor(as.numeric(as.character(evaluation_data$PA)))
  predictions <- predict(model_object, newdata = evaluation_data, type = "prob")[, 2]
  
  max.mcc.val <- max_mcc(predictions, observations)$max.threshold
  pred_thresh_mcc <- as.factor(ifelse(predictions > max.mcc.val, 1, 0))
  
  max.tss.val <- ecospat::ecospat.max.tss(predictions, observations)$max.threshold
  pred_thresh_tss <- as.factor(ifelse(predictions > max.tss.val, 1, 0))
  
  pred_binary <- as.factor(as.numeric(as.character(
    predict(model_object, newdata = evaluation_data, type = "response")
  )))
  
  metric_one <- function(PREDS, threshold_name, threshold_value) {
    cm_all <- caret::confusionMatrix(
      data = as.factor(PREDS),
      reference = as.factor(observations),
      positive = "1",
      mode = "everything"
    )
    
    cm <- cm_all$table
    TN <- cm[1, 1]
    FN <- cm[1, 2]
    FP <- cm[2, 1]
    TP <- cm[2, 2]
    
    data.frame(
      fold = fold_id,
      ntree = ntree,
      samp0 = samp0,
      threshold_method = threshold_name,
      threshold_value = threshold_value,
      n_pres_testing = sum(as.numeric(as.character(observations)) == 1, na.rm = TRUE),
      n_abs_testing = sum(as.numeric(as.character(observations)) == 0, na.rm = TRUE),
      prevalence_testing = mean(as.numeric(as.character(observations)), na.rm = TRUE),
      mcc = mltools::mcc(preds = PREDS, actuals = observations),
      sensitivity = TP / (TP + FN),
      specificity = TN / (TN + FP),
      tss = (TP / (TP + FN)) + (TN / (TN + FP)) - 1,
      sorensen = (2 * TP) / (FN + (2 * TP) + FP),
      jaccard = TP / (FN + TP + FP),
      auc = suppressMessages(as.numeric(
        pROC::auc(
          response = as.numeric(as.character(observations)),
          predictor = as.numeric(predictions)
        )
      )),
      auc_pr = suppressMessages(as.numeric(
        yardstick::pr_auc_vec(
          truth = observations,
          estimate = as.numeric(predictions)
        )
      ))
    )
  }
  
  bind_rows(
    metric_one(pred_thresh_mcc, "mcc", max.mcc.val),
    metric_one(pred_thresh_tss, "tss", max.tss.val),
    metric_one(pred_binary, "binary_pred", 0.5)
  )
}

# this function moves point records onto the nearest valid raster cell when a point falls on a cell with missing data
snap_points_to_valid_raster <- function(df, xcol, ycol, snap_rast, max_snap_distance_m = NULL) {
  stopifnot(inherits(snap_rast, "SpatRaster"))
  stopifnot(all(c(xcol, ycol) %in% names(df)))
  
  pts_sf <- st_as_sf(df, coords = c(xcol, ycol), crs = 4326)
  pts_xy <- st_coordinates(pts_sf)
  
  vals_now <- terra::extract(snap_rast, pts_xy)[[1]]
  
  valid_cells <- which(!is.na(terra::values(snap_rast)))
  valid_xy <- terra::xyFromCell(snap_rast, valid_cells)
  
  valid_sf <- st_as_sf(
    data.frame(cell = valid_cells, x = valid_xy[, 1], y = valid_xy[, 2]),
    coords = c("x", "y"),
    crs = 4326
  )
  
  snapped_xy <- pts_xy
  needs_snap <- is.na(vals_now)
  snap_distance_m <- rep(0, nrow(df))
  snapped_ok <- rep(TRUE, nrow(df))
  
  if (any(needs_snap)) {
    pts_sf_3035 <- st_transform(pts_sf, 3035)
    valid_sf_3035 <- st_transform(valid_sf, 3035)
    
    nearest_idx <- st_nearest_feature(pts_sf_3035[needs_snap, ], valid_sf_3035)
    nearest_valid_3035 <- valid_sf_3035[nearest_idx, ]
    
    dists <- as.numeric(
      st_distance(
        pts_sf_3035[needs_snap, ],
        nearest_valid_3035,
        by_element = TRUE
      )
    )
    
    nearest_valid <- st_transform(nearest_valid_3035, 4326)
    
    if (!is.null(max_snap_distance_m)) {
      allow_snap <- dists <= max_snap_distance_m
    } else {
      allow_snap <- rep(TRUE, length(dists))
    }
    
    idx_na <- which(needs_snap)
    
    if (any(allow_snap)) {
      snapped_xy[idx_na[allow_snap], ] <- st_coordinates(nearest_valid[allow_snap, ])
    }
    
    snap_distance_m[idx_na] <- dists
    snapped_ok[idx_na] <- allow_snap
  }
  
  final_cells <- terra::cellFromXY(snap_rast, snapped_xy)
  final_xy <- terra::xyFromCell(snap_rast, final_cells)
  
  out <- df
  out[[xcol]] <- final_xy[, 1]
  out[[ycol]] <- final_xy[, 2]
  out$.snapped_from_na__ <- needs_snap
  out$.snap_distance_m__ <- snap_distance_m
  out$.snapped_ok__ <- snapped_ok
  
  out
}

# makes the RF return the predicted probability of presence for each row or raster cell.
rf_prob_fun <- function(model, data) {
  predict(model, newdata = as.data.frame(data), type = "prob")[, "1"]
}

#creates one standardized summary row for a species run.
make_status_row <- function(target_species, status,
                            n_records_original = NA_integer_,
                            n_records_model = NA_integer_,
                            best_ntree = NA_real_,
                            best_samp0 = NA_real_) {
  tibble(
    species_name = target_species,
    status = status,
    n_records_original = n_records_original,
    n_records_model = n_records_model,
    best_ntree = best_ntree,
    best_samp0 = best_samp0
  )
}

#generates and saves response curves for each predictor in the fitted Random Forest model.
make_response_curves <- function(model, data, species_name, out_dir_png, out_dir_csv) {
  vars_use <- colnames(data)[colnames(data) != "PA"]
  
  if (length(vars_use) == 0) {
    message("No predictor variables found for response curves: ", species_name)
    return(invisible(NULL))
  }
  
  out_list <- list()
  
  for (v in vars_use) {
    pd <- tryCatch(
      pdp::partial(
        object = model,
        pred.var = v,
        train = data[, vars_use, drop = FALSE],
        prob = TRUE,
        which.class = "1",
        grid.resolution = 30
      ),
      error = function(e) {
        message("Response curve failed for ", species_name, " / ", v, ": ", e$message)
        return(NULL)
      }
    )
    
    if (is.null(pd)) next
    
    if ("yhat" %in% names(pd)) {
      names(pd)[names(pd) == "yhat"] <- "prediction"
    }
    
    pd$variable <- v
    out_list[[v]] <- pd
    
    p <- ggplot(pd, aes(x = .data[[v]], y = prediction)) +
      geom_line(linewidth = 1) +
      theme_bw() +
      labs(
        title = paste("Response curve -", species_name),
        subtitle = v,
        x = v,
        y = "Predicted probability of presence"
      )
    
    ggsave(
      filename = file.path(
        out_dir_png,
        paste0(gsub(" ", "_", species_name), "_response_", v, ".png")
      ),
      plot = p,
      width = 6,
      height = 4
    )
  }
  
  if (length(out_list) > 0) {
    out_df <- bind_rows(out_list)
    write.csv(
      out_df,
      file = file.path(
        out_dir_csv,
        paste0(gsub(" ", "_", species_name), "_response_curves.csv")
      ),
      row.names = FALSE
    )
  } else {
    message("No response curves were generated for ", species_name)
  }
}

###############################################################################
# 3) Inputs
###############################################################################
stopifnot(inherits(env_file, "SpatRaster"))

missing_vars <- setdiff(vars, names(env_file))
if (length(missing_vars) > 0) {
  stop("Missing vars in env_file: ", paste(missing_vars, collapse = ", "))
}

snap_rast <- env_file[["stream_strahler"]]

spdata <- read.csv(pa_points_file)
stopifnot(all(c("species_name", "X", "Y", "PA") %in% names(spdata)))

po_pl <- read_sf(po_basin_file) %>% st_make_valid()

sp_sf <- st_as_sf(spdata, coords = c("X", "Y"), crs = 4326)
sp_sf2 <- st_transform(sp_sf, st_crs(po_pl))

sp_in <- sp_sf2 %>%
  filter(st_intersects(., po_pl, sparse = FALSE)[, 1])

spdata_PoOnly <- sp_in %>%
  mutate(
    X = st_coordinates(.)[, 1],
    Y = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry()

species_records <- spdata_PoOnly %>%
  group_by(species_name) %>%
  summarise(
    n_presence = sum(PA == 1, na.rm = TRUE),
    n_absence = sum(PA == 0, na.rm = TRUE),
    n_total = n(),
    .groups = "drop"
  ) %>%
  filter(n_presence >= min_pres_records, n_absence > 0)

species_list <- sort(species_records$species_name)

###############################################################################
# 3.1 Some adjustments in the species data
###############################################################################
spdata_PoOnly$myID <- 1:nrow(spdata_PoOnly)

# Remove wrong records of Rutilus pigus in Lake Garda
spdata_PoOnly2 <- spdata_PoOnly %>% 
  filter(!myID %in% c(200636, 200611, 200606))

# Correct Lampetra records based on Lukas and Bárbara information
spdata_PoOnly3 <- spdata_PoOnly2 %>%
  mutate(
    species_name_original = species_name,
    species_name = case_when(
      str_detect(species_name, regex("Lampetra", ignore_case = TRUE)) & X < 8.03 ~ 
        "Lampetra sp. upper Po",
      
      str_detect(species_name, regex("Lampetra", ignore_case = TRUE)) & X > 8.03 ~ 
        "Lampetra zanandreai",
      
      TRUE ~ species_name
    )
  )

# it seems that the name Scardinius erythrophthalmus has been used in the past under a wrong taxonomic identificaiton. The records were of native species, but very likely of a S. hesperidicus. Presence of erythrophthalmus seems to be rare. # Same for telestes souffia; there's not record of its introduction in the Po
spdata_PoOnly4 <- spdata_PoOnly3 %>%
  mutate(
    species_name_original = if_else(
      is.na(species_name_original),
      species_name,
      species_name_original
    ),
    species_name = case_when(
      species_name == "Scardinius erythrophthalmus" ~ "Scardinius hesperidicus",
      species_name == "Telestes souffia" ~ "Telestes muticellus",
      TRUE ~ species_name
    )
  )


# These are taxa to remove:
taxa_to_remove <- c( "Phoxinus spp.", "Gobio spp.", "Squalius squalus")
spdata_PoOnly5 <- spdata_PoOnly4 %>%
  filter(!species_name %in% taxa_to_remove)

###############################################################################
# 4) Check distribution of the records per year
###############################################################################
spdata_PoOnly5 %>%
  filter(sampling_year > 1980) %>%
  ggplot(aes(x = sampling_year)) +
  geom_histogram(binwidth = 1, boundary = 1980) +
  labs(
    x = "Sampling year",
    y = "Number of records",
    title = "Sampling years after 1980"
  ) +
  theme_minimal()

ref_years <- c(1992, 2000, 2020)

year_closest <- spdata_PoOnly5 %>%
  filter(!is.na(sampling_year)) %>%
  mutate(
    closest_year = ref_years[
      max.col(-abs(outer(sampling_year, ref_years, "-")), ties.method = "first")
    ]
  ) %>%
  count(closest_year) %>%
  mutate(
    fraction = n / sum(n),
    percent = 100 * fraction
  )

year_closest

spdata_PoOnly <- spdata_PoOnly5

###############################################################################
# 4) Per-species runner
###############################################################################
run_one_species_rf <- function(target_species) {
  message("Running species: ", target_species)
  
  spdata_subset <- spdata_PoOnly %>%
    filter(species_name == target_species) %>%
    dplyr::select(species_name, 
                  X, 
                  Y,
                  PA,
                  dataset_name_level1,
                  sampling_year
                  ) %>%
    rename(Longitude = X, Latitude = Y)
  
  spdata_subset_snapped <- snap_points_to_valid_raster(
    df = spdata_subset,
    xcol = "Longitude",
    ycol = "Latitude",
    snap_rast = snap_rast,
    max_snap_distance_m = 1000
  )
  
  spdata_subset_snapped_ok <- spdata_subset_snapped %>%
    filter(.snapped_ok__)
  
  if (sum(spdata_subset_snapped_ok$PA == 1, na.rm = TRUE) < min_pres_records) {
    return(make_status_row(
      target_species,
      "skipped: too few presences after snapping",
      n_records_original = nrow(spdata_subset)
    ))
  }
  
  if (sum(spdata_subset_snapped_ok$PA == 0, na.rm = TRUE) == 0) {
    return(make_status_row(
      target_species,
      "skipped: no absences after snapping",
      n_records_original = nrow(spdata_subset)
    ))
  }
  
  orig_pts <- st_as_sf(spdata_subset, coords = c("Longitude", "Latitude"), crs = 4326)
  
  kept_pts <- spdata_subset_snapped %>%
    dplyr::filter(.snapped_ok__) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  removed_pts <- spdata_subset_snapped %>%
    dplyr::filter(!.snapped_ok__) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  # Split by presence / absence for snapping diagnostic map
  orig_pres <- orig_pts %>% dplyr::filter(PA == 1)
  # orig_abs  <- orig_pts %>% dplyr::filter(PA == 0)
  
  kept_pres <- kept_pts %>% dplyr::filter(PA == 1)
  # kept_abs  <- kept_pts %>% dplyr::filter(PA == 0)
  
  removed_pres <- removed_pts %>% dplyr::filter(PA == 1)
  # removed_abs  <- removed_pts %>% dplyr::filter(PA == 0)
  
  # m_snap <- mapview(snap_rast, layer.name = "stream_strahler") +
  #   # mapview(
  #   #   orig_pres,
  #   #   col.regions = "darkblue",
  #   #   cex = 10,
  #   #   layer.name = "Original presences"
  #   # ) +
  #   # # mapview(
  #   # #   orig_abs,
  #   # #   col.regions = "lightblue",
  #   # #   cex = 2,
  #   # #   layer.name = "Original absences"
  #   # # ) +
  #   mapview(
  #     kept_pres,
  #     col.regions = "red",
  #     cex = 10,
  #     layer.name = "Snapped-kept presences"
  #   ) +
  #   # mapview(
  #   #   kept_abs,
  #   #   col.regions = "orange",
  #   #   cex = 2,
  #   #   layer.name = "Snapped-kept absences"
  #   # ) +
  #   # mapview(
  #   #   removed_abs,
  #   #   col.regions = "pink",
  #   #   cex = 2,
  #   #   layer.name = "Rejected absences"
  #   # ) +
  #   mapview(
  #     removed_pres,
  #     col.regions = "darkgray",
  #     cex = 10,
  #     layer.name = "Rejected presences"
  #   ) 
  # 
  # htmlwidgets::saveWidget(
  #   m_snap@map,
  #   file = file.path(dd, "snapped_raw_maps",
  #                    paste0(gsub(" ", "_", target_species), "_snapped_map.html")),
  #   selfcontained = TRUE
  # )
  
  ##########
  ##########
  ##########
 
  m_snap <- make_snap_leaflet(
    snap_rast = snap_rast,
    kept_pres = kept_pres,
    removed_pres = removed_pres,
    target_species = target_species
  )
  
  htmlwidgets::saveWidget(
    m_snap,
    file = file.path(
      dd,
      "snapped_raw_maps",
      paste0(gsub(" ", "_", target_species), "_snapped_map.html")
    ),
    selfcontained = TRUE
  )
  
  ##########  
  ##########
  ##########
  pa_vect <- terra::vect(
    spdata_subset_snapped_ok,
    geom = c("Longitude", "Latitude"),
    crs = "EPSG:4326"
  )
  
  pa_env <- terra::extract(env_file[[vars]], pa_vect, ID = FALSE) %>%
    as.data.frame()
  
  pa_full <- bind_cols(spdata_subset_snapped_ok, pa_env) %>%
    tidyr::drop_na()
  
  if (sum(pa_full$PA == 1, na.rm = TRUE) < min_pres_records) {
    return(make_status_row(
      target_species,
      "skipped: too few presences after extraction",
      n_records_original = nrow(spdata_subset),
      n_records_model = nrow(pa_full)
    ))
  }
  
  if (sum(pa_full$PA == 0, na.rm = TRUE) == 0) {
    return(make_status_row(
      target_species,
      "skipped: no absences after extraction",
      n_records_original = nrow(spdata_subset),
      n_records_model = nrow(pa_full)
    ))
  }
  
  pa_df <- pa_full %>%
    dplyr::select(species_name, Longitude, Latitude, PA, all_of(vars)) %>%
    distinct()
  
  pa_sf <- st_as_sf(pa_df, coords = c("Longitude", "Latitude"), crs = 4326) %>%
    st_transform(3035)
  
  n_occ <- sum(pa_df$PA == 1, na.rm = TRUE)
  k <- ceiling(n_occ / 10)
  if (k < 2) k <- 2
  if (k > 5) k <- 5
  
  k_folds_pa <- blockCV::spatialBlock(
    speciesData = pa_sf,
    species = "PA",
    theRange = range_size,
    k = k,
    selection = "random",
    iteration = 200,
    biomod2Format = TRUE,
    xOffset = 0,
    yOffset = 0,
    verbose = FALSE,
    progress = FALSE,
    showBlocks = FALSE
  )
  
  block_sf <- st_as_sf(k_folds_pa$blocks) %>% mutate(block_id = folds)
  
  pa_join <- st_join(pa_sf, block_sf[, c("block_id")], join = st_intersects, left = TRUE)
  
  pa_cv <- pa_join %>%
    st_drop_geometry() %>%
    rename(folds = block_id) %>%
    filter(!is.na(folds))
  
  fold_ids <- sort(unique(pa_cv$folds))
  results_list <- list()
  
  for (fold_id in fold_ids) {
    train_df <- pa_cv %>% filter(folds != fold_id) %>% dplyr::select(-folds)
    test_df  <- pa_cv %>% filter(folds == fold_id) %>% dplyr::select(-folds)
    
    if (length(unique(train_df$PA)) < 2) next
    if (length(unique(test_df$PA)) < 2) next
    
    best_eval <- NULL
    best_mcc_val <- -Inf
    
    for (ntree in ntree_grid) {
      for (samp0 in samp0_grid) {
        fit_obj <- fit_rf_simple(
          train_df = train_df,
          variables = vars,
          ntree = ntree,
          samp0 = samp0
        )
        
        eval_df <- evaluate_pa_rf(
          evaluation_data = dplyr::select(test_df, PA, all_of(fit_obj$selected_vars)),
          model_object = fit_obj$model,
          fold_id = fold_id,
          ntree = ntree,
          samp0 = samp0
        )
        
        mcc_val <- eval_df %>%
          filter(threshold_method == "mcc") %>%
          pull(mcc)
        
        if (length(mcc_val) == 1 && !is.na(mcc_val) && mcc_val > best_mcc_val) {
          best_mcc_val <- mcc_val
          best_eval <- eval_df %>%
            mutate(
              selected_ntree = ntree,
              selected_samp0 = samp0,
              n_selected_vars = length(fit_obj$selected_vars)
            )
        }
      }
    }
    
    if (!is.null(best_eval)) {
      results_list[[paste0("fold_", fold_id)]] <- best_eval
    }
  }
  
  results_df <- bind_rows(results_list)
  
  if (nrow(results_df) == 0) {
    return(make_status_row(
      target_species,
      "skipped: no valid CV results",
      n_records_original = nrow(spdata_subset),
      n_records_model = nrow(pa_full)
    ))
  }
  
  write.csv(
    results_df,
    file = file.path(dd, "pa_rf_cv", paste0(gsub(" ", "_", target_species), "_pa_rf_cv_results.csv")),
    row.names = FALSE
  )
  
  best_combo <- results_df %>%
    filter(threshold_method == "mcc") %>%
    group_by(selected_ntree, selected_samp0) %>%
    summarise(mean_mcc = mean(mcc, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_mcc)) %>%
    slice(1)
  
  final_fit <- fit_rf_simple(
    train_df = pa_df,
    variables = vars,
    ntree = best_combo$selected_ntree[[1]],
    samp0 = best_combo$selected_samp0[[1]]
  )
  
  saveRDS(
    final_fit,
    file = file.path(dd, "final_fit", paste0(gsub(" ", "_", target_species), "_final_pa_rf_model.rds"))
  )
  
  writeLines(
    final_fit$selected_vars,
    con = file.path(dd, "final_fit", paste0(gsub(" ", "_", target_species), "_selected_variables.txt"))
  )
  
  imp <- importance(final_fit$model)
  
  if (is.matrix(imp)) {
    imp_df <- data.frame(variable = rownames(imp), imp, check.names = FALSE)
    
    if ("MeanDecreaseAccuracy" %in% colnames(imp_df)) {
      vip <- imp_df %>% dplyr::select(variable, importance = MeanDecreaseAccuracy)
      ylab_vip <- "MeanDecreaseAccuracy"
    } else if ("MeanDecreaseGini" %in% colnames(imp_df)) {
      vip <- imp_df %>% dplyr::select(variable, importance = MeanDecreaseGini)
      ylab_vip <- "MeanDecreaseGini"
    } else {
      vip <- imp_df %>% dplyr::select(variable, importance = 2)
      ylab_vip <- colnames(imp_df)[2]
    }
  } else {
    vip <- data.frame(variable = names(imp), importance = as.numeric(imp))
    ylab_vip <- "Importance"
  }
  
  vip <- vip %>% arrange(desc(importance))
  
  p_vip <- ggplot(vip, aes(x = reorder(variable, importance), y = importance)) +
    geom_col() +
    coord_flip() +
    theme_bw() +
    labs(
      title = paste("Variable importance -", target_species),
      x = NULL,
      y = ylab_vip
    )
  
  ggsave(
    filename = file.path(dd, "var_importance", paste0(gsub(" ", "_", target_species), "_variable_importance.png")),
    plot = p_vip,
    width = 8,
    height = 5
  )
  
  make_response_curves(
    model = final_fit$model,
    data = pa_df[, c("PA", final_fit$selected_vars), drop = FALSE],
    species_name = target_species,
    out_dir_png = file.path(dd, "response_curves", "png"),
    out_dir_csv = file.path(dd, "response_curves", "csv")
  )
  
  pred_raster <- terra::predict(
    env_file[[final_fit$selected_vars]],
    final_fit$model,
    fun = rf_prob_fun,
    na.rm = TRUE
  )
  
  pred_raster <- terra::mask(pred_raster, snap_rast)
  names(pred_raster) <- "rf_suitability"
  
  terra::writeRaster(
    pred_raster,
    filename = file.path(dd, "rf_suitability", "tif", paste0(gsub(" ", "_", target_species), "_rf_suitability.tif")),
    overwrite = TRUE
  )
  
  png(
    filename = file.path(dd, "rf_suitability", "png", paste0(gsub(" ", "_", target_species), "_rf_suitability.png")),
    width = 1000,
    height = 800
  )
  plot(pred_raster, main = paste("RF suitability -", target_species))
  dev.off()
  
  pres_pts <- pa_df %>%
    filter(PA == 1) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  abs_pts <- pa_df %>%
    filter(PA == 0) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  
  ###
  # m_pred <- mapview(
  #   pred_raster,
  #   layer.name = paste("RF suitability -", target_species),
  #   col.regions = viridis::viridis(10),
  #   at = seq(0, 1, by = 0.1)
  # )  +
  #   mapview(
  #     pres_pts,
  #     col.regions = "red",
  #     cex = 2,
  #     layer.name = "Presences"
  #   ) +
  #   mapview(
  #     abs_pts,
  #     col.regions = "lightblue",
  #     cex = 2,
  #     layer.name = "Absences"
  #   )
  #   
  #   htmlwidgets::saveWidget(
  #     m_pred@map,
  #     file = file.path(dd, "rf_suitability", 
  #                      "mapview", 
  #                      paste0(gsub(" ", "_", target_species), "_rf_suitability.html")),
  #     selfcontained = TRUE
  #   )
  
  # Reproject everything to WGS84 for leaflet ------------------------------
  if (terra::crs(pred_raster, proj = TRUE) != "EPSG:4326") {
    pred_raster_leaf <- terra::project(pred_raster, "EPSG:4326")
  } else {
    pred_raster_leaf <- pred_raster
  }
  
  if (nrow(pres_pts) > 0) pres_pts <- st_transform(pres_pts, 4326)
  if (nrow(abs_pts) > 0)  abs_pts  <- st_transform(abs_pts, 4326)
  
  # Optional: reduce raster resolution to make html lighter ----------------
  pred_raster_leaf <- terra::aggregate(pred_raster_leaf, fact = 2)
  
  # Palette for suitability raster -----------------------------------------
  pal_pred <- colorNumeric(
    palette = viridisLite::viridis(10),
    domain = c(0, 1),
    na.color = "transparent"
  )
  
  # Optional popup text -----------------------------------------------------
  if (nrow(pres_pts) > 0) {
    pres_popup <- paste0(
      "<b>Type:</b> Presence<br/>",
      "<b>Species:</b> ", target_species
    )
  }
  
  if (nrow(abs_pts) > 0) {
    abs_popup <- paste0(
      "<b>Type:</b> Absence<br/>",
      "<b>Species:</b> ", target_species
    )
  }
  
  # Build leaflet map -------------------------------------------------------
  m_pred <- leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
    addProviderTiles(providers$CartoDB.Positron) |>
    
    addRasterImage(
      pred_raster_leaf,
      colors = pal_pred,
      opacity = 0.8,
      group = "RF suitability"
    ) |>
    
    addLegend(
      pal = pal_pred,
      values = c(0, 1),
      title = paste("RF suitability -", target_species),
      position = "bottomright"
    )
  
  # Add presences -----------------------------------------------------------
  if (nrow(pres_pts) > 0) {
    m_pred <- m_pred |>
      addCircleMarkers(
        data = pres_pts,
        radius = 5,
        color = "black",
        weight = 0.8,
        fillColor = "red",
        fillOpacity = 0.9,
        popup = pres_popup,
        group = "Presences"
      )
  }
  
  # Add absences ------------------------------------------------------------
  if (nrow(abs_pts) > 0) {
    m_pred <- m_pred |>
      addCircleMarkers(
        data = abs_pts,
        radius = 5,
        color = "black",
        weight = 0.8,
        fillColor = "lightblue",
        fillOpacity = 0.9,
        popup = abs_popup,
        group = "Absences"
      )
  }
  
  # Add layer control boxes -------------------------------------------------
  m_pred <- m_pred |>
    addLayersControl(
      overlayGroups = c("RF suitability", "Presences", "Absences"),
      options = layersControlOptions(collapsed = FALSE)
    )
  
  # Save --------------------------------------------------------------------
  htmlwidgets::saveWidget(
    m_pred,
    file = file.path(
      dd, "rf_suitability", "leaflet",
      paste0(gsub(" ", "_", target_species), "_rf_suitability_leaflet.html")
    ),
    selfcontained = TRUE
  )
  
  ####
  meta <- list(
    target_species = target_species,
    vars = vars,
    natural_vars = natural_vars,
    anthropogenic_vars = anthropogenic_vars,
    best_ntree = best_combo$selected_ntree[[1]],
    best_samp0 = best_combo$selected_samp0[[1]],
    selected_vars = final_fit$selected_vars,
    n_records_original = nrow(spdata_subset),
    n_records_snapped_ok = nrow(spdata_subset_snapped_ok),
    n_records_model = nrow(pa_full),
    n_presences_model = sum(pa_full$PA == 1, na.rm = TRUE),
    n_absences_model = sum(pa_full$PA == 0, na.rm = TRUE)
  )
  
  saveRDS(
    meta,
    file = file.path(dd, "metadata", paste0(gsub(" ", "_", target_species), "_run_metadata.rds"))
  )
  
  make_status_row(
    target_species,
    "ok",
    n_records_original = nrow(spdata_subset),
    n_records_model = nrow(pa_full),
    best_ntree = best_combo$selected_ntree[[1]],
    best_samp0 = best_combo$selected_samp0[[1]]
  )
}

###############################################################################
# 5) Make a map with snapped ponts
###############################################################################
make_snap_leaflet <- function(
    snap_rast,
    kept_pres,
    removed_pres,
    target_species
) {
  
  # Prepare points ----------------------------------------------------------
  kept_pres <- kept_pres %>%
    dplyr::mutate(
      status = "Kept presences",
      decade = dplyr::case_when(
        is.na(sampling_year) ~ "Unknown",
        TRUE ~ paste0(floor(sampling_year / 10) * 10, "s")
      )
    )
  
  removed_pres <- removed_pres %>%
    dplyr::mutate(
      status = "Rejected presences",
      decade = dplyr::case_when(
        is.na(sampling_year) ~ "Unknown",
        TRUE ~ paste0(floor(sampling_year / 10) * 10, "s")
      )
    )
  
  pts_all <- dplyr::bind_rows(kept_pres, removed_pres)
  
  # Define decades and palette ---------------------------------------------
  decades <- unique(pts_all$decade)
  decades_no_unknown <- sort(decades[decades != "Unknown"])
  decades <- c(decades_no_unknown, "Unknown")
  decades <- decades[decades %in% unique(pts_all$decade)]
  
  pal_decade <- colorFactor(
    palette = viridisLite::viridis(length(decades)),
    domain = decades
  )
  
  # Reproject raster to WGS84 if needed for leaflet ------------------------
  if (!grepl("4326", terra::crs(snap_rast))) {
    snap_rast_leaf <- terra::project(snap_rast, "EPSG:4326")
  } else {
    snap_rast_leaf <- snap_rast
  }
  
  # Reduce raster resolution to make leaflet html lighter ------------------
  snap_rast_leaf <- terra::aggregate(snap_rast_leaf, fact = 2)
  
  # Make sure sf points are also in WGS84 ----------------------------------
  if (nrow(kept_pres) > 0) {
    kept_pres <- sf::st_transform(kept_pres, 4326)
  }
  if (nrow(removed_pres) > 0) {
    removed_pres <- sf::st_transform(removed_pres, 4326)
  }
  
  # Start map ---------------------------------------------------------------
  pal_stream <- colorNumeric(
    palette = "Blues",
    domain = terra::values(snap_rast_leaf)[!is.na(terra::values(snap_rast_leaf))],
    na.color = "transparent"
  )
  
  m <- leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
    addProviderTiles(providers$CartoDB.Positron) |>
    addRasterImage(
      snap_rast_leaf,
      colors = pal_stream,
      opacity = 0.7,
      group = "stream_strahler"
    )
  
  # Add kept points grouped by dataset -------------------------------------
  if (nrow(kept_pres) > 0) {
    kept_datasets <- sort(unique(kept_pres$dataset_name_level1))
    
    for (ds in kept_datasets) {
      xx <- kept_pres %>% dplyr::filter(dataset_name_level1 == ds)
      
      popup_txt <- paste0(
        "<b>Species:</b> ", xx$species_name, "<br/>",
        "<b>Status:</b> ", xx$status, "<br/>",
        "<b>Dataset:</b> ", xx$dataset_name_level1, "<br/>",
        "<b>Year:</b> ", ifelse(is.na(xx$sampling_year), "Unknown", xx$sampling_year), "<br/>",
        "<b>Decade:</b> ", xx$decade
      )
      
      m <- m |>
        addCircleMarkers(
          data = xx,
          radius = 5,
          stroke = TRUE,
          weight = 0.7,
          color = "black",
          fillColor = ~pal_decade(decade),
          fillOpacity = 0.9,
          popup = popup_txt,
          group = paste0("Kept - ", ds)
        )
    }
  }
  
  # Add removed points grouped by dataset ----------------------------------
  if (nrow(removed_pres) > 0) {
    removed_datasets <- sort(unique(removed_pres$dataset_name_level1))
    
    for (ds in removed_datasets) {
      xx <- removed_pres %>% dplyr::filter(dataset_name_level1 == ds)
      
      popup_txt <- paste0(
        "<b>Species:</b> ", xx$species_name, "<br/>",
        "<b>Status:</b> ", xx$status, "<br/>",
        "<b>Dataset:</b> ", xx$dataset_name_level1, "<br/>",
        "<b>Year:</b> ", ifelse(is.na(xx$sampling_year), "Unknown", xx$sampling_year), "<br/>",
        "<b>Decade:</b> ", xx$decade
      )
      
      coords <- sf::st_coordinates(xx)
      
      icon_list <- lapply(seq_len(nrow(xx)), function(i) {
        fill_col <- pal_decade(xx$decade[i])
        
        svg <- paste0(
          "data:image/svg+xml;utf8,",
          utils::URLencode(
            paste0(
              "<svg xmlns='http://www.w3.org/2000/svg' width='20' height='20' viewBox='0 0 20 20'>",
              "<polygon points='10,2 18,10 10,18 2,10' ",
              "fill='", fill_col, "' stroke='black' stroke-width='1'/>",
              "</svg>"
            ),
            reserved = TRUE
          )
        )
        
        leaflet::icons(
          iconUrl = svg,
          iconWidth = 12,
          iconHeight = 12,
          iconAnchorX = 6,
          iconAnchorY = 6
        )
      })
      
      for (i in seq_len(nrow(xx))) {
        m <- m |>
          addMarkers(
            lng = coords[i, 1],
            lat = coords[i, 2],
            icon = icon_list[[i]],
            popup = popup_txt[i],
            group = paste0("Rejected - ", ds)
          )
      }
    }
  }
  
  # Overlay groups ----------------------------------------------------------
  overlay_groups <- "stream_strahler"
  
  if (nrow(kept_pres) > 0) {
    overlay_groups <- c(overlay_groups, paste0("Kept - ", kept_datasets))
  }
  
  if (nrow(removed_pres) > 0) {
    overlay_groups <- c(overlay_groups, paste0("Rejected - ", removed_datasets))
  }
  
  m <- m |>
    addLayersControl(
      overlayGroups = overlay_groups,
      options = layersControlOptions(collapsed = FALSE)
    )
  
  if (length(decades) > 0) {
    m <- m |>
      addLegend(
        position = "bottomright",
        pal = pal_decade,
        values = decades,
        title = paste(target_species, "- decade"),
        opacity = 1
      )
  }
  
  return(m)
}

###############################################################################
# 5) Run all species
###############################################################################
all_species_results <- purrr::map_dfr(species_list[1:15], function(sp) {
  tryCatch(
    run_one_species_rf(sp),
    error = function(e) {
      make_status_row(
        sp,
        paste("error:", e$message)
      )
    }
  )
})


write.csv(
  all_species_results,
  file = file.path(dd, "all_species_summary_1_15.csv"),
  row.names = FALSE
)

cat("\nDone.\n")

###############################################################################
###############################################################################
###############################################################################
# 5) Generate cumminity response curves per varible 
###############################################################################
###############################################################################
###############################################################################

###############################################################################
# Plot Random Forest response curves across species
# One plot per predictor
###############################################################################

library(tidyverse)
library(viridis)

# Folder containing the species response curve CSVs
response_csv_dir <- "results/1_PA/2025_04_24/response_curves/csv"

# Output folder for community response plots
out_dir <- "results/1_PA/2025_04_24/response_curves/community_plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

###############################################################################
# 1) Read all response-curve CSV files
###############################################################################

csv_files <- list.files(
  response_csv_dir,
  pattern = "_response_curves\\.csv$",
  full.names = TRUE
)

response_all <- csv_files %>%
  set_names() %>%
  map_dfr(function(f) {
    
    x <- read_csv(f, show_col_types = FALSE)
    
    species_name <- basename(f) %>%
      str_remove("_response_curves\\.csv$") %>%
      str_replace_all("_", " ")
    
    x %>%
      mutate(species_name = species_name)
  })

###############################################################################
# 2) Convert to long format
#    This extracts the actual x value used for each response curve
###############################################################################

response_long <- response_all %>%
  pivot_longer(
    cols = -c(species_name, prediction, variable),
    names_to = "predictor",
    values_to = "x_value"
  ) %>%
  filter(variable == predictor) %>%
  filter(!is.na(x_value)) %>%
  mutate(
    variable = as.character(variable),
    species_name = as.character(species_name)
  )

###############################################################################
# 3) Plot one figure per predictor
###############################################################################

predictors <- sort(unique(response_long$variable))

for (v in predictors) {
  
  plot_data <- response_long %>%
    filter(variable == v)
  
  p <- ggplot(
    plot_data,
    aes(
      x = x_value,
      y = prediction,
      group = species_name,
      color = species_name
    )
  ) +
    geom_line(linewidth = 0.9, alpha = 0.8) +
    theme_bw() +
    labs(
      title = paste("Community response curves:", v),
      x = v,
      y = "Predicted probability of presence",
      color = "Species"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  ggsave(
    filename = file.path(out_dir, paste0("community_response_", v, ".png")),
    plot = p,
    width = 8,
    height = 5,
    dpi = 300
  )
}

###############################################################################
# 4) Optional: save all plots into a single PDF
###############################################################################

pdf(
  file = file.path(out_dir, "community_response_curves_all_predictors.pdf"),
  width = 8,
  height = 5
)

for (v in predictors) {
  
  plot_data <- response_long %>%
    filter(variable == v)
  
  p <- ggplot(
    plot_data,
    aes(
      x = x_value,
      y = prediction,
      group = species_name,
      color = species_name
    )
  ) +
    geom_line(linewidth = 0.9, alpha = 0.8) +
    theme_bw() +
    labs(
      title = paste("Community response curves:", v),
      x = v,
      y = "Predicted probability of presence",
      color = "Species"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  print(p)
}

dev.off()

###############################################################################
# Optional: normalized response curves
# Each species response is scaled from 0 to 1 within each predictor
###############################################################################

response_long_scaled <- response_long %>%
  group_by(species_name, variable) %>%
  mutate(
    prediction_scaled = {
      r <- max(prediction, na.rm = TRUE) - min(prediction, na.rm = TRUE)
      if (is.na(r) || r == 0) {
        rep(NA_real_, n())
      } else {
        (prediction - min(prediction, na.rm = TRUE)) / r
      }
    }
  ) %>%
  ungroup()

out_dir_scaled <- file.path(out_dir, "scaled")
dir.create(out_dir_scaled, showWarnings = FALSE, recursive = TRUE)

for (v in predictors) {
  
  plot_data <- response_long_scaled %>%
    filter(variable == v)
  
  p <- ggplot(
    plot_data,
    aes(
      x = x_value,
      y = prediction_scaled,
      group = species_name,
      color = species_name
    )
  ) +
    geom_line(linewidth = 0.9, alpha = 0.8) +
    theme_bw() +
    labs(
      title = paste("Scaled community response curves:", v),
      x = v,
      y = "Scaled predicted suitability",
      color = "Species"
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  ggsave(
    filename = file.path(out_dir_scaled, paste0("scaled_community_response_", v, ".png")),
    plot = p,
    width = 8,
    height = 5,
    dpi = 300
  )
}

###############################################################################
# 5) Generate Binary maps from suitability models
###############################################################################
tif.list <- list.files(
  path = "results/1_PA/2025_04_24/rf_suitability/tif",
  pattern = "\\.tif$",
  full.names = TRUE
  )

tif.files <- lapply(tif.list, rast)

csv.files <- list.files(
  path = "results/1_PA/2025_04_24/pa_rf_cv/",
  pattern = "\\.csv$",
  full.names = TRUE
)

summary.res <- lapply(csv.files, read.csv)

tif.files2 <- tif.files
tif.files2_bin <- list()
  
for (i in seq_along(tif.files2)) {
  # Assess the threshold for the best model:
  threshold <- summary.res[[i]][which.max(summary.res[[i]]$mcc), ]$threshold_value
  
  # Convert the suitability model in a binary value depending on the threshold
  tif.files2[[i]] [tif.files2[[i]] >= threshold] <- 1
  tif.files2[[i]] [tif.files2[[i]] < threshold] <- 0
  
  # old_name <- sources(tif.files[[i]])
  old_stem <- tools::file_path_sans_ext(basename(sources(tif.files[[i]])))
  tif.files2_bin[[i]] <- tif.files2[[i]]

  writeRaster(tif.files2[[i]], 
              paste0(
                "results/1_PA/2025_04_24/rf_suitability/",
                "tif_binary/", old_stem, "_b.tif"
              ),
              overwrite = TRUE
  )
}