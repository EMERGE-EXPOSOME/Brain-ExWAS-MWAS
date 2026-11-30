## ===== Full Pipeline: Merge c18/hilic + WQS by Chemical Group ===== ##
library(dplyr)
library(stringr)
library(MASS)
library(qgcomp)
library(gWQS)
library(ggplot2)
library(tidytext)

project_root <- normalizePath(Sys.getenv("BRAIN_EXPOSOMICS_ROOT", unset = "."),
                              winslash = "/", mustWork = TRUE)
project_path <- function(path) file.path(project_root, path)

## ---- Input paths for both datasets ----
# C18 inputs
met_path_c18 <- project_path("/1_Input_dataset/6_qcomp_group/Cleaned_data_for_MWAS_c18.csv")
map_path_c18 <- project_path("/1_Input_dataset/6_qcomp_group/Chemical_Feature_Mapping_c18.csv")

# HILIC inputs
met_path_hilic <- project_path("/1_Input_dataset/6_qcomp_group/Cleaned_data_for_MWAS_hilic.csv")
map_path_hilic <- project_path("/1_Input_dataset/6_qcomp_group/Chemical_Feature_Mapping_hilic.csv")

# Shared demographics
demo_path <- project_path("/1_Input_dataset/6_qcomp_group/Cleaned_data_demographics.csv")

# Output paths
out_rdata <- project_path("/2_Output_dataset/6_qcomp_group/Main_merged_c18_hilic_notimputed.RData")
out_csv   <- project_path("/5_development/3_Results/6_qcomp_group/Main_merged_c18_hilic_notimputed.csv")
out_wqs_csv <- project_path("/5_development/3_Results/6_qcomp_group/WQS_results_by_chemical_group.csv")
out_wqs_rdata <- project_path("/5_development/2_Output_dataset/6_qcomp_group/WQS_models_by_chemical_group.RData")

## ===== Options =====
do_impute <- FALSE   # TRUE = min/2 imputation on features; FALSE = skip

# Name of the column in mapping files that contains chemical group/class
# Adjust this to match your actual column name (e.g., "Group", "Chemical_Class", "Category", etc.)
group_column_name <- "Group"  

## ===== Helper function to process each dataset =====
process_dataset <- function(met_path, map_path, demo, platform_name) {
  
  message("\n========== Processing ", platform_name, " dataset ==========")
  
  ## Load metabolite data
  met <- read.csv(met_path, check.names = FALSE)
  map <- read.csv(map_path)
  
  ## Harmonize IDs
  clean_id <- function(x) toupper(trimws(as.character(x)))
  met <- met %>% mutate(Sample_ID = clean_id(Sample_ID))
  
  ## Merge with demographics
  merged <- met %>% left_join(demo, by = "Sample_ID")
  
  ## ===== Outcomes (auto from *_num or *_new) =====
  # ABC
  if ("ABC_num" %in% names(merged)) {
    merged$ABC <- factor(as.numeric(as.character(merged$ABC_num)), levels = 0:3, ordered = TRUE)
  } else if ("ABC_new" %in% names(merged)) {
    x <- str_to_lower(merged$ABC_new)
    merged$ABC <- case_when(
      x %in% c("none","no","0") ~ 0L,
      str_detect(x,"low")       ~ 1L,
      str_detect(x,"inter")     ~ 2L,
      str_detect(x,"high")      ~ 3L,
      TRUE ~ NA_integer_
    ) %>% factor(levels = 0:3, ordered = TRUE)
  }
  
  # CERAD
  if ("CERAD_num" %in% names(merged)) {
    merged$CERAD <- factor(as.numeric(as.character(merged$CERAD_num)), levels = 0:3, ordered = TRUE)
  } else if ("CERAD_new" %in% names(merged)) {
    y <- str_to_lower(merged$CERAD_new)
    merged$CERAD <- case_when(
      str_detect(y,"none")     ~ 0L,
      str_detect(y,"sparse")   ~ 1L,
      str_detect(y,"moder")    ~ 2L,
      str_detect(y,"frequent") ~ 3L,
      TRUE ~ NA_integer_
    ) %>% factor(levels = 0:3, ordered = TRUE)
  }
  
  # Braak (0..6 numeric or "Stage X")
  if ("Braak_Stage_num" %in% names(merged)) {
    bnum <- as.numeric(as.character(merged$Braak_Stage_num))
    labs <- c("0","I","II","III","IV","V","VI")
    merged$Braak_Stage <- factor(labs[pmin(pmax(bnum,0),6) + 1], levels = labs, ordered = TRUE)
  } else if ("Braak_Stage_new" %in% names(merged)) {
    tmp <- toupper(trimws(str_replace_all(merged$Braak_Stage_new, "(?i)stage\\s*", "")))
    tmp[!tmp %in% c("0","I","II","III","IV","V","VI")] <- NA
    merged$Braak_Stage <- factor(tmp, levels = c("0","I","II","III","IV","V","VI"), ordered = TRUE)
  }
  
  ## ===== Covariates =====
  # Race (restrict to White/Black per paper)
  if ("race" %in% names(merged)) {
    r <- trimws(as.character(merged$race))
    r[!(r %in% c("White","Black"))] <- NA
    merged$race <- factor(r, levels = c("White","Black"))
  }
  
  # Sex
  if ("sex" %in% names(merged)) merged$sex <- factor(merged$sex)
  
  # APOE ε4 count from APOE_FINAL or ApoE (counts '4')
  if ("APOE_FINAL" %in% names(merged)) {
    n4 <- stringr::str_count(as.character(merged$APOE_FINAL), "4")
  } else if ("ApoE" %in% names(merged)) {
    n4 <- stringr::str_count(as.character(merged$ApoE), "4")
  } else {
    n4 <- NA_integer_
  }
  if (!all(is.na(n4))) {
    n4[!(n4 %in% c(0,1,2))] <- NA
    merged$APOE_e4_count <- factor(n4, levels = c(0,1,2))
  }
  
  ## ===== Feature selection via Final_Feature_ID =====
  feat_ids <- unique(na.omit(suppressWarnings(as.integer(map$Final_Feature_ID))))
  feat_cols <- paste0("V", feat_ids)
  exo_cols <- intersect(feat_cols, names(merged))
  message("Found ", length(exo_cols), " mapped feature columns.")
  
  ## ===== Optional imputation: min/2 on features =====
  if (isTRUE(do_impute)) {
    message("Imputing feature NAs with min/2 per column...")
    merged[exo_cols] <- lapply(merged[exo_cols], function(x) {
      if (all(is.na(x))) return(x)
      m <- min(x, na.rm = TRUE)
      x[is.na(x)] <- m / 2
      x
    })
  } else {
    message("Skipping imputation (do_impute = FALSE).")
  }
  
  ## ===== Keep only Sample_IDs starting with 'E' =====
  merged <- merged %>% filter(grepl("^E", Sample_ID))
  
  ## Rename feature columns to include platform prefix to avoid collisions
  old_names <- exo_cols
  new_names <- paste0(platform_name, "_", exo_cols)
  names(merged)[match(old_names, names(merged))] <- new_names
  
  return(list(
    data = merged,
    feature_cols = new_names,
    map = map
  ))
}

## ===== Load demographics once =====
demo <- read.csv(demo_path, check.names = FALSE)
clean_id <- function(x) toupper(trimws(as.character(x)))
demo <- demo %>% 
  mutate(Sample_ID = clean_id(Sample_ID)) %>%
  arrange(Sample_ID) %>% 
  distinct(Sample_ID, .keep_all = TRUE)

## ===== Process both datasets =====
c18_processed <- process_dataset(met_path_c18, map_path_c18, demo, "c18")
hilic_processed <- process_dataset(met_path_hilic, map_path_hilic, demo, "hilic")

## ===== Merge c18 and hilic datasets =====
message("\n========== Merging c18 and hilic datasets ==========")

# Identify common demographic/outcome columns
demo_cols <- c("Sample_ID", "ABC", "Braak_Stage", "CERAD", "ADI_NATRANK",
               "Age_MY", "race", "sex", "edu_cat", "APOE_e4_count", "PMI_MY")
demo_cols <- demo_cols[demo_cols %in% names(c18_processed$data)]

# Get feature columns only
c18_features <- c18_processed$feature_cols
hilic_features <- hilic_processed$feature_cols

# Select columns using base R indexing
c18_cols_to_keep <- c(demo_cols, c18_features)
c18_cols_to_keep <- c18_cols_to_keep[c18_cols_to_keep %in% names(c18_processed$data)]

hilic_cols_to_keep <- c("Sample_ID", hilic_features)
hilic_cols_to_keep <- hilic_cols_to_keep[hilic_cols_to_keep %in% names(hilic_processed$data)]

# Merge datasets
data2 <- c18_processed$data[, c18_cols_to_keep] %>%
  full_join(
    hilic_processed$data[, hilic_cols_to_keep],
    by = "Sample_ID"
  )

message("Merged dataset dimensions: ", nrow(data2), " rows × ", ncol(data2), " columns")
message("C18 features: ", length(c18_features))
message("HILIC features: ", length(hilic_features))
message("Total features: ", length(c18_features) + length(hilic_features))

## ===== Reorder columns =====
all_features <- c(c18_features, hilic_features)
other_cols <- setdiff(names(data2), c(demo_cols, all_features))
data2 <- data2[, c(demo_cols, all_features, other_cols)]

## ===== Create feature-to-group mapping =====
message("\n========== Creating feature-to-group mapping ==========")

# Check if group column exists in mapping files
if (!group_column_name %in% names(c18_processed$map)) {
  stop("Column '", group_column_name, "' not found in c18 mapping file. ",
       "Available columns: ", paste(names(c18_processed$map), collapse = ", "))
}
if (!group_column_name %in% names(hilic_processed$map)) {
  stop("Column '", group_column_name, "' not found in hilic mapping file. ",
       "Available columns: ", paste(names(hilic_processed$map), collapse = ", "))
}

# Create mapping for c18
c18_map_subset <- c18_processed$map[, c("Final_Feature_ID", group_column_name, "CNAME")]
c18_map_subset$feature_name <- paste0("c18_V", c18_map_subset$Final_Feature_ID)
c18_map_subset$platform <- "c18"
names(c18_map_subset)[names(c18_map_subset) == group_column_name] <- "chemical_group"

# Create mapping for hilic
hilic_map_subset <- hilic_processed$map[, c("Final_Feature_ID", group_column_name, "CNAME")]
hilic_map_subset$feature_name <- paste0("hilic_V", hilic_map_subset$Final_Feature_ID)
hilic_map_subset$platform <- "hilic"
names(hilic_map_subset)[names(hilic_map_subset) == group_column_name] <- "chemical_group"

# Combine mappings
feature_group_map <- bind_rows(c18_map_subset, hilic_map_subset)

# Clean up group names (remove NAs, trim whitespace)
feature_group_map <- feature_group_map %>%
  filter(!is.na(chemical_group) & chemical_group != "" & chemical_group != "NA") %>%
  mutate(chemical_group = trimws(as.character(chemical_group)))

# Only keep features that are in our analysis dataset
feature_group_map <- feature_group_map %>%
  filter(feature_name %in% all_features)

message("Feature-to-group mapping created:")
group_summary <- feature_group_map %>%
  group_by(chemical_group, platform) %>%
  summarise(n_features = n(), .groups = "drop") %>%
  arrange(chemical_group, platform)
print(group_summary)

total_groups <- feature_group_map %>%
  pull(chemical_group) %>%
  unique() %>%
  length()
message("\nTotal unique chemical groups: ", total_groups)

## ===== Filter out features with >50% missing values =====
message("\n========== Filtering features by missingness threshold ==========")

missingness_threshold <- 0.50  # 50% threshold - adjust as needed

# Calculate missingness for each feature
feature_missingness <- data.frame(
  feature = all_features,
  n_total = nrow(data2),
  n_missing = sapply(data2[, all_features], function(x) sum(is.na(x))),
  stringsAsFactors = FALSE
)

feature_missingness$pct_missing <- feature_missingness$n_missing / feature_missingness$n_total

# Identify features to keep (below threshold)
features_to_keep <- feature_missingness %>%
  filter(pct_missing <= missingness_threshold) %>%
  pull(feature)

features_to_remove <- setdiff(all_features, features_to_keep)

message("Features before filtering: ", length(all_features))
message("Features with >", missingness_threshold * 100, "% missing: ", length(features_to_remove))
message("Features after filtering: ", length(features_to_keep))

# Show summary by platform
if (length(features_to_remove) > 0) {
  removed_summary <- data.frame(
    feature = features_to_remove,
    platform = ifelse(grepl("^c18_", features_to_remove), "c18", "hilic")
  ) %>%
    group_by(platform) %>%
    summarise(n_removed = n(), .groups = "drop")
  
  message("\nFeatures removed by platform:")
  print(removed_summary)
}

# Update all_features list
all_features <- features_to_keep

# Update feature_group_map to only include retained features
feature_group_map <- feature_group_map %>%
  filter(feature_name %in% all_features)

# Show updated group summary
message("\nUpdated feature-to-group mapping after filtering:")
group_summary_filtered <- feature_group_map %>%
  group_by(chemical_group, platform) %>%
  summarise(n_features = n(), .groups = "drop") %>%
  arrange(chemical_group, platform)
print(group_summary_filtered)

# Check for groups with too few features
min_features_per_group <- 2
groups_with_few_features <- group_summary_filtered %>%
  group_by(chemical_group) %>%
  summarise(total_features = sum(n_features), .groups = "drop") %>%
  filter(total_features < min_features_per_group)

if (nrow(groups_with_few_features) > 0) {
  message("\nWARNING: The following chemical groups have fewer than ", 
          min_features_per_group, " features after filtering:")
  print(groups_with_few_features)
  message("These groups will be skipped in mixture analysis.")
}

# Update data2 column order with filtered features
c18_features_filtered <- features_to_keep[grepl("^c18_", features_to_keep)]
hilic_features_filtered <- features_to_keep[grepl("^hilic_", features_to_keep)]

message("\nC18 features after filtering: ", length(c18_features_filtered))
message("HILIC features after filtering: ", length(hilic_features_filtered))

# Reorder columns in data2
other_cols <- setdiff(names(data2), c(demo_cols, all_features))
data2 <- data2[, c(demo_cols, all_features, other_cols)]


## ===== Save merged dataset =====
save(data2, c18_processed, hilic_processed, feature_group_map, file = out_rdata)
message("\nSaved merged dataset to: ", out_rdata)

## ===== Run ordinal logistic models on merged dataset =====
message("\n========== Running ordinal logistic regression models ==========")

ad_markers <- intersect(c("ABC", "Braak_Stage", "CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists for modeling
covars_num <- c("Age_MY", "ADI_NATRANK", "PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race", "sex", "edu_cat", "APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

rows <- list()
k <- 0L

for (mk in ad_markers) {
  message("Processing marker: ", mk)
  
  for (feat in all_features) {
    
    vars <- unique(c(mk, feat, covars_num, covars_fac))
    cc <- complete.cases(data2[, vars, drop = FALSE])
    dfm <- data2[cc, vars, drop = FALSE]
    if (nrow(dfm) < 10) next
    
    if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- as.numeric(dfm[[feat]])
    if (sd(dfm[[feat]], na.rm = TRUE) == 0) next
    
    fml <- as.formula(paste(mk, "~", feat, "+", 
                            paste(covars_num, collapse = " + "), "+", 
                            paste(covars_fac, collapse = " + ")))
    
    fit <- try(polr(fml, data = dfm, Hess = TRUE, na.action = na.omit), silent = TRUE)
    if (inherits(fit, "try-error")) next
    
    beta <- fit$coefficients[feat]
    se <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
    if (is.na(se)) next
    
    OR <- exp(beta)
    CI_low <- exp(beta - 1.96 * se)
    CI_high <- exp(beta + 1.96 * se)
    z <- beta / se
    p <- 2 * pnorm(-abs(z))
    
    # Determine platform
    platform <- ifelse(grepl("^c18_", feat), "c18", "hilic")
    
    k <- k + 1L
    rows[[k]] <- data.frame(
      marker = mk,
      platform = platform,
      feature = feat,
      OR = OR, 
      CI_low = CI_low, 
      CI_high = CI_high,
      z = z, 
      p.value = p,
      stringsAsFactors = FALSE
    )
  }
}

if (length(rows) == 0) stop("No models fit; check missingness and covariates.")

results <- bind_rows(rows)

## ===== Merge with chemical names and groups =====
results <- results %>%
  left_join(
    feature_group_map[, c("feature_name", "chemical_group", "CNAME", "Final_Feature_ID")],
    by = c("feature" = "feature_name")
  )

## ===== Adjust p-values by marker =====
results <- results %>%
  group_by(marker) %>%
  mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  arrange(marker, p_adj_BH, p.value)

message("\nTop 20 results:")
print(head(results, 20))

## ===== Save ordinal regression results =====
write.csv(results, out_csv, row.names = FALSE)
cat("\nOrdinal regression results written to:\n  ", out_csv, "\n")

## ===== Summary statistics =====
message("\n========== Ordinal Regression Summary ==========")
message("Total models fit: ", nrow(results))
message("C18 models: ", sum(results$platform == "c18"))
message("HILIC models: ", sum(results$platform == "hilic"))
message("Significant (p < 0.05): ", sum(results$p.value < 0.05))
message("Significant after BH correction (p_adj < 0.05): ", sum(results$p_adj_BH < 0.05, na.rm = TRUE))


## ========================================================================
## ===== CUSTOM MIXTURE ANALYSIS BY CHEMICAL GROUP (Ordinal Logistic) =====
## ========================================================================

message("\n\n========== Starting Mixture Analysis by Chemical Group ==========")
message("Using custom quantile-based approach with ordinal logistic regression")

## ===== Mixture Analysis Settings =====
# Choose which outcome to analyze
outcome_var <- "Braak_Stage"  # Can also use "ABC", "Braak_Stage" or "CERAD"

# Analysis parameters
n_bootstrap <- 200    # Number of bootstrap iterations (increase to 1000+ for final analysis)
quantiles <- 4        # Number of quantiles for exposure binning (4 = quartiles)
seed_value <- 123     # For reproducibility

## ===== Prepare data for mixture analysis =====
# Ensure outcome is ordered factor
if (!inherits(data2[[outcome_var]], "ordered")) {
  if (outcome_var == "ABC") {
    data2[[outcome_var]] <- factor(data2[[outcome_var]], levels = 0:3, ordered = TRUE)
  } else if (outcome_var == "CERAD") {
    data2[[outcome_var]] <- factor(data2[[outcome_var]], levels = 0:3, ordered = TRUE)
  } else if (outcome_var == "Braak_Stage") {
    data2[[outcome_var]] <- factor(data2[[outcome_var]], 
                                   levels = c("0","I","II","III","IV","V","VI"), 
                                   ordered = TRUE)
  }
}

# Covariates already prepared above
message("Outcome variable: ", outcome_var)
message("Numeric covariates: ", paste(covars_num, collapse = ", "))
message("Factor covariates: ", paste(covars_fac, collapse = ", "))

## ===== Function to create quantile-based mixture index =====
create_mixture_index <- function(data, exposure_cols, n_quantiles = 4) {
  # Convert exposures to quantiles (0 to n_quantiles-1)
  quantile_data <- data[, exposure_cols, drop = FALSE]
  
  for (col in exposure_cols) {
    # Check if column has sufficient variation
    col_values <- quantile_data[[col]]
    unique_vals <- length(unique(col_values[!is.na(col_values)]))
    
    if (unique_vals <= 1) {
      # No variation - assign all to 0
      quantile_data[[col]] <- 0
    } else if (unique_vals < n_quantiles) {
      # Few unique values - use them directly
      quantile_data[[col]] <- as.numeric(factor(col_values, exclude = NA)) - 1
      quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
    } else {
      # Sufficient variation - use quantiles
      breaks <- quantile(col_values, 
                         probs = seq(0, 1, length.out = n_quantiles + 1),
                         na.rm = TRUE)
      
      # Check if breaks are unique
      if (length(unique(breaks)) < length(breaks)) {
        # Breaks not unique - use rank-based approach
        ranks <- rank(col_values, na.last = "keep", ties.method = "average")
        quantile_data[[col]] <- as.numeric(cut(ranks, 
                                               breaks = n_quantiles,
                                               include.lowest = TRUE,
                                               labels = FALSE)) - 1
        quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
      } else {
        # Normal quantile assignment
        quantile_data[[col]] <- as.numeric(cut(col_values, 
                                               breaks = breaks,
                                               include.lowest = TRUE,
                                               labels = FALSE)) - 1
        quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
      }
    }
  }
  
  # Sum across all exposures to create mixture index
  mixture_index <- rowSums(quantile_data, na.rm = TRUE)
  
  return(list(
    index = mixture_index,
    quantile_data = quantile_data
  ))
}

## ===== Function to run mixture analysis for one chemical group =====
run_mixture_for_chemical_group <- function(data_full, feature_map, group_name, outcome, 
                                           covars_num, covars_fac, n_boot, n_quant, seed) {
  
  message("\n========== Running Mixture Analysis for Chemical Group: ", group_name, " ==========")
  
  # Get features for this group
  group_features <- feature_map %>%
    filter(chemical_group == group_name) %>%
    pull(feature_name)
  
  message("Features in this group: ", length(group_features))
  
  if (length(group_features) < 2) {
    warning("Chemical group '", group_name, "' has fewer than 2 features. Skipping.")
    return(NULL)
  }
  
  # Select complete cases for analysis
  analysis_vars <- c(outcome, group_features, covars_num, covars_fac)
  analysis_vars <- unique(analysis_vars[analysis_vars %in% names(data_full)])
  
  data_complete <- data_full[complete.cases(data_full[, analysis_vars]), ]
  
  message("Complete cases: ", nrow(data_complete), " out of ", nrow(data_full))
  
  if (nrow(data_complete) < 40) {
    warning("Too few complete cases (n=", nrow(data_complete), ") for group ", group_name)
    return(NULL)
  }
  
  # Check for features with zero variance
  feature_vars <- sapply(data_complete[, group_features], function(x) var(x, na.rm = TRUE))
  zero_var_features <- names(feature_vars[feature_vars == 0 | is.na(feature_vars)])
  
  if (length(zero_var_features) > 0) {
    message("Removing ", length(zero_var_features), " features with zero variance")
    group_features <- setdiff(group_features, zero_var_features)
  }
  
  if (length(group_features) < 2) {
    warning("After removing zero-variance features, group '", group_name, 
            "' has fewer than 2 features. Skipping.")
    return(NULL)
  }
  
  message("Features included in mixture: ", length(group_features))
  
  # Create mixture index
  mixture_result <- create_mixture_index(data_complete, group_features, n_quant)
  data_complete$mixture_index <- mixture_result$index
  
  # Build formula with mixture index
  covar_formula <- paste(c(covars_num, covars_fac), collapse = " + ")
  if (covar_formula != "") {
    formula_str <- paste0(outcome, " ~ mixture_index + ", covar_formula)
  } else {
    formula_str <- paste0(outcome, " ~ mixture_index")
  }
  
  message("Formula: ", formula_str)
  
  # Fit main model
  main_model <- try({
    polr(as.formula(formula_str), data = data_complete, Hess = TRUE)
  }, silent = FALSE)
  
  if (inherits(main_model, "try-error")) {
    warning("Main model failed for chemical group ", group_name)
    return(NULL)
  }
  
  # Extract coefficient for mixture index
  main_coef <- coef(main_model)["mixture_index"]
  main_se <- sqrt(diag(vcov(main_model)))["mixture_index"]
  main_or <- exp(main_coef)
  main_ci_low <- exp(main_coef - 1.96 * main_se)
  main_ci_high <- exp(main_coef + 1.96 * main_se)
  main_z <- main_coef / main_se
  main_p <- 2 * pnorm(-abs(main_z))
  
  message("Mixture effect - OR: ", round(main_or, 3), 
          " (95% CI: ", round(main_ci_low, 3), "-", round(main_ci_high, 3), 
          "), p = ", format.pval(main_p, digits = 3))
  
  # Bootstrap for feature weights
  message("Running bootstrap to estimate feature weights (n = ", n_boot, ")...")
  set.seed(seed)
  
  boot_weights <- matrix(NA, nrow = n_boot, ncol = length(group_features))
  colnames(boot_weights) <- group_features
  
  for (b in 1:n_boot) {
    # Bootstrap sample
    boot_idx <- sample(1:nrow(data_complete), nrow(data_complete), replace = TRUE)
    boot_data <- data_complete[boot_idx, ]
    
    # Fit model with each feature individually
    for (feat in group_features) {
      feat_formula <- paste0(outcome, " ~ ", feat)
      if (covar_formula != "") {
        feat_formula <- paste0(feat_formula, " + ", covar_formula)
      }
      
      feat_model <- try({
        polr(as.formula(feat_formula), data = boot_data, Hess = TRUE)
      }, silent = TRUE)
      
      if (!inherits(feat_model, "try-error")) {
        feat_coef <- coef(feat_model)[feat]
        if (!is.na(feat_coef)) {
          boot_weights[b, feat] <- feat_coef
        }
      }
    }
  }
  
  # Calculate mean weights and normalize
  mean_weights <- colMeans(boot_weights, na.rm = TRUE)
  
  # Check if we have valid weights
  if (all(is.na(mean_weights))) {
    warning("All bootstrap weights are NA for group ", group_name, ". Using equal weights.")
    mean_weights <- rep(1, length(group_features))
    names(mean_weights) <- group_features
  }
  
  # Replace any remaining NAs with 0
  mean_weights[is.na(mean_weights)] <- 0
  
  # Normalize weights to sum to 1 (absolute values)
  abs_weights <- abs(mean_weights)
  
  # Handle case where all weights are 0 or NA
  sum_abs <- sum(abs_weights, na.rm = TRUE)
  if (is.na(sum_abs) || sum_abs == 0) {
    normalized_weights <- rep(1/length(mean_weights), length(mean_weights))
    warning("Could not normalize weights for group ", group_name, ". Using equal weights.")
  } else {
    normalized_weights <- abs_weights / sum_abs
  }
  
  # Create weights dataframe
  weights_df <- data.frame(
    mix_name = group_features,
    raw_coef = mean_weights,
    normalized_weight = normalized_weights,
    direction = ifelse(mean_weights > 0, "Positive", "Negative"),
    stringsAsFactors = FALSE
  )
  
  weights_df$chemical_group <- group_name
  weights_df$platform <- ifelse(grepl("^c18_", weights_df$mix_name), "c18", "hilic")
  
  # Merge with chemical names
  weights_df <- weights_df %>%
    left_join(
      feature_map[, c("feature_name", "CNAME", "Final_Feature_ID")],
      by = c("mix_name" = "feature_name")
    )
  
  # Sort by absolute weight
  weights_df <- weights_df %>% arrange(desc(normalized_weight))
  
  message("Top 5 weighted features:")
  print(head(weights_df[, c("mix_name", "CNAME", "normalized_weight", "direction")], 5))
  
  result_list <- list(
    chemical_group = group_name,
    n_samples = nrow(data_complete),
    n_features = length(group_features),
    main_model = main_model,
    mixture_coef = main_coef,
    mixture_se = main_se,
    mixture_or = main_or,
    mixture_ci = c(main_ci_low, main_ci_high),
    mixture_p = main_p,
    weights = weights_df,
    formula = formula_str
  )
  
  return(result_list)
}

## ===== Run mixture analysis separately for each chemical group =====
chemical_groups <- unique(feature_group_map$chemical_group)
chemical_groups <- sort(chemical_groups)

message("\nFound ", length(chemical_groups), " chemical groups:")
print(chemical_groups)

# Store results
mixture_results_list <- list()

for (chem_grp in chemical_groups) {
  
  mixture_res <- run_mixture_for_chemical_group(
    data_full = data2,
    feature_map = feature_group_map,
    group_name = chem_grp,
    outcome = outcome_var,
    covars_num = covars_num,
    covars_fac = covars_fac,
    n_boot = n_bootstrap,
    n_quant = quantiles,
    seed = seed_value
  )
  
  if (!is.null(mixture_res)) {
    mixture_results_list[[as.character(chem_grp)]] <- mixture_res
  }
}

## ===== Compile results into summary table =====
if (length(mixture_results_list) == 0) {
  stop("No mixture models successfully fit. Check data completeness and group definitions.")
}

summary_rows <- list()

for (grp_name in names(mixture_results_list)) {
  res <- mixture_results_list[[grp_name]]
  
  summary_rows[[grp_name]] <- data.frame(
    Chemical_Group = res$chemical_group,
    Outcome = outcome_var,
    N_samples = res$n_samples,
    N_features = res$n_features,
    Mixture_OR = res$mixture_or,
    Mixture_CI_low = res$mixture_ci[1],
    Mixture_CI_high = res$mixture_ci[2],
    Mixture_coef = res$mixture_coef,
    Mixture_SE = res$mixture_se,
    Mixture_p_value = res$mixture_p,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

mixture_summary_table <- bind_rows(summary_rows)

# Add significance indicators
mixture_summary_table <- mixture_summary_table %>%
  mutate(
    significant = ifelse(Mixture_p_value < 0.05, "Yes", "No"),
    direction = ifelse(Mixture_OR > 1, "Increased Risk", "Decreased Risk")
  ) %>%
  arrange(Mixture_p_value)

message("\n========== Mixture Analysis Summary Results ==========")
print(mixture_summary_table)

## ===== Compile all weights into one table =====
all_mixture_weights <- bind_rows(lapply(mixture_results_list, function(x) x$weights))

# Sort by group and weight
all_mixture_weights <- all_mixture_weights %>% 
  arrange(chemical_group, desc(normalized_weight))

## ===== Save mixture analysis results =====
# Save summary table
write.csv(mixture_summary_table, 
          gsub("\\.csv$", "_summary.csv", out_wqs_csv), 
          row.names = FALSE)

# Save all weights
write.csv(all_mixture_weights, out_wqs_csv, row.names = FALSE)

# Save full model objects
save(mixture_results_list, mixture_summary_table, all_mixture_weights, 
     feature_group_map, file = out_wqs_rdata)

message("\n========== Mixture Analysis Results saved ==========")
message("Summary: ", gsub("\\.csv$", "_summary.csv", out_wqs_csv))
message("Weights: ", out_wqs_csv)
message("Models: ", out_wqs_rdata)

## ===== Plot 2: Top weights by chemical group =====
# Get top 10 features per group
top_mixture_weights <- all_mixture_weights %>%
  group_by(chemical_group) %>%
  slice_max(order_by = normalized_weight, n = 10, with_ties = FALSE) %>%
  arrange(desc(normalized_weight)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

# Shorten feature names for plotting
top_mixture_weights <- top_mixture_weights %>%
  mutate(display_name = ifelse(!is.na(CNAME) & CNAME != "", 
                               paste0(substr(CNAME, 1, 30)),
                               substr(mix_name, 1, 20)))

p2 <- ggplot(top_mixture_weights, 
             aes(x = reorder(display_name, normalized_weight), 
                 y = normalized_weight, 
                 fill = direction)) +
  geom_col() +
  coord_flip() +
  facet_grid(chemical_group ~ ., scales = "free_y", space = "free_y") +  # KEY CHANGE!
  labs(title = paste("Top 10 Feature Weights by Chemical Group for", outcome_var),
       subtitle = "Weights represent relative contribution to mixture effect (normalized to sum to 1)",
       x = "Feature (Chemical Name)",
       y = "Normalized Weight",
       fill = "Direction") +
  scale_fill_manual(values = c("Positive" = "#E74C3C", "Negative" = "#3498DB")) +
  theme_bw() +
  theme(axis.text.y = element_text(size = 10),
        strip.text = element_text(face = "bold"))

print(p2)
ggsave(gsub("\\.csv$", "_top_weights.png", out_wqs_csv), 
       plot = p2, width = 10, height = 15)  # Note: adjust height, not width

message("\nPlots saved:")
message("  1. ", gsub("\\.csv$", "_coefficients.pdf", out_wqs_csv))
message("  2. ", gsub("\\.csv$", "_top_weights.pdf", out_wqs_csv))
message("  3. ", gsub("\\.csv$", "_platform_contribution.pdf", out_wqs_csv))

## ===== Final summary =====
message("\n========== Analysis Complete ==========")
message("Chemical groups analyzed: ", length(mixture_results_list))
message("Significant mixture effects (p < 0.05): ", 
        sum(mixture_summary_table$Mixture_p_value < 0.05))

if (any(mixture_summary_table$Mixture_p_value < 0.05)) {
  message("\nSignificant chemical groups:")
  sig_groups <- mixture_summary_table %>% 
    filter(Mixture_p_value < 0.05)
  sig_groups <- sig_groups[, c("Chemical_Group", "Mixture_OR", "Mixture_CI_low", 
                               "Mixture_CI_high", "Mixture_p_value", "direction")]
  print(sig_groups)
}

message("\n========== All outputs saved successfully ==========")
message("Merged data: ", out_rdata)
message("Ordinal regression: ", out_csv)
message("Mixture analysis summary: ", gsub("\\.csv$", "_summary.csv", out_wqs_csv))
message("Mixture weights: ", out_wqs_csv)
message("Mixture models: ", out_wqs_rdata)








project_root <- normalizePath(Sys.getenv("BRAIN_EXPOSOMICS_ROOT", unset = "."),
                              winslash = "/", mustWork = TRUE)
project_path <- function(path) file.path(project_root, path)
# Settings: defaults match the two source scripts.
q_levels <- 4L
missingness_threshold <- 0.40
qgcomp_do_impute <- FALSE
qgcomp_min_n <- 40L
run_qgcomp_bootstrap <- FALSE
qgcomp_bootstrap <- 500L
seed_value <- 123L
run_custom <- TRUE
run_qgcomp <- TRUE
# A fresh directory prevents overwriting previous results, including reruns.
output_root <- file.path(project_root, "3_Results", "6_mixture_combined")
dir.create(output_root, recursive=TRUE, showWarnings=FALSE)
run_dir <- tempfile(pattern=paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir=output_root)
dir.create(run_dir)
writeLines(capture.output(sessionInfo()), file.path(run_dir, "session_info.txt"))
write.csv(data.frame(q=q_levels, missingness_threshold=missingness_threshold,
                     custom_do_impute=custom_do_impute, qgcomp_do_impute=qgcomp_do_impute,
                     custom_min_n=custom_min_n, qgcomp_min_n=qgcomp_min_n,
                     custom_bootstrap=custom_bootstrap, run_qgcomp_bootstrap=run_qgcomp_bootstrap,
                     qgcomp_bootstrap=qgcomp_bootstrap, seed=seed_value),
          file.path(run_dir, "settings.csv"), row.names=FALSE)

# A. Original custom analysis ----------------------------------------------
run_custom_analysis <- function() {
  out_dir <- file.path(run_dir, "custom_ordinal")
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
  ## ---- Input paths for both datasets ----
  # C18 inputs
  met_path_c18 <- project_path("1_Input_dataset/6_qcomp_group/Cleaned_data_for_MWAS_c18.csv")
  map_path_c18 <- project_path("1_Input_dataset/6_qcomp_group/Chemical_Feature_Mapping_c18.csv")
  
  # HILIC inputs
  met_path_hilic <- project_path("1_Input_dataset/6_qcomp_group/Cleaned_data_for_MWAS_hilic.csv")
  map_path_hilic <- project_path("1_Input_dataset/6_qcomp_group/Chemical_Feature_Mapping_hilic.csv")
  
  # Shared demographics
  demo_path <- project_path("1_Input_dataset/6_qcomp_group/Cleaned_data_demographics.csv")
  
  ## ===== Options =====
  do_impute <- custom_do_impute
  
  # Name of the column in mapping files that contains chemical group/class
  # Adjust this to match your actual column name (e.g., "Group", "Chemical_Class", "Category", etc.)
  group_column_name <- "Group"  
  
  ## ===== Helper function to process each dataset =====
  process_dataset <- function(met_path, map_path, demo, platform_name) {
    
    message("\n========== Processing ", platform_name, " dataset ==========")
    
    ## Load metabolite data
    met <- read.csv(met_path, check.names = FALSE)
    map <- read.csv(map_path)
    
    ## Harmonize IDs
    clean_id <- function(x) toupper(trimws(as.character(x)))
    met <- met %>% mutate(Sample_ID = clean_id(Sample_ID))
    
    ## Merge with demographics
    merged <- met %>% left_join(demo, by = "Sample_ID")
    
    ## ===== Outcomes (auto from *_num or *_new) =====
    # ABC
    if ("ABC_num" %in% names(merged)) {
      merged$ABC <- factor(as.numeric(as.character(merged$ABC_num)), levels = 0:3, ordered = TRUE)
    } else if ("ABC_new" %in% names(merged)) {
      x <- str_to_lower(merged$ABC_new)
      merged$ABC <- case_when(
        x %in% c("none","no","0") ~ 0L,
        str_detect(x,"low")       ~ 1L,
        str_detect(x,"inter")     ~ 2L,
        str_detect(x,"high")      ~ 3L,
        TRUE ~ NA_integer_
      ) %>% factor(levels = 0:3, ordered = TRUE)
    }
    
    # CERAD
    if ("CERAD_num" %in% names(merged)) {
      merged$CERAD <- factor(as.numeric(as.character(merged$CERAD_num)), levels = 0:3, ordered = TRUE)
    } else if ("CERAD_new" %in% names(merged)) {
      y <- str_to_lower(merged$CERAD_new)
      merged$CERAD <- case_when(
        str_detect(y,"none")     ~ 0L,
        str_detect(y,"sparse")   ~ 1L,
        str_detect(y,"moder")    ~ 2L,
        str_detect(y,"frequent") ~ 3L,
        TRUE ~ NA_integer_
      ) %>% factor(levels = 0:3, ordered = TRUE)
    }
    
    # Braak (0..6 numeric or "Stage X")
    if ("Braak_Stage_num" %in% names(merged)) {
      bnum <- as.numeric(as.character(merged$Braak_Stage_num))
      labs <- c("0","I","II","III","IV","V","VI")
      merged$Braak_Stage <- factor(labs[pmin(pmax(bnum,0),6) + 1], levels = labs, ordered = TRUE)
    } else if ("Braak_Stage_new" %in% names(merged)) {
      tmp <- toupper(trimws(str_replace_all(merged$Braak_Stage_new, "(?i)stage\\s*", "")))
      tmp[!tmp %in% c("0","I","II","III","IV","V","VI")] <- NA
      merged$Braak_Stage <- factor(tmp, levels = c("0","I","II","III","IV","V","VI"), ordered = TRUE)
    }
    
    ## ===== Covariates =====
    # Race (restrict to White/Black per paper)
    if ("race" %in% names(merged)) {
      r <- trimws(as.character(merged$race))
      r[!(r %in% c("White","Black"))] <- NA
      merged$race <- factor(r, levels = c("White","Black"))
    }
    
    # Sex
    if ("sex" %in% names(merged)) merged$sex <- factor(merged$sex)
    
    # APOE ε4 count from APOE_FINAL or ApoE (counts '4')
    if ("APOE_FINAL" %in% names(merged)) {
      n4 <- stringr::str_count(as.character(merged$APOE_FINAL), "4")
    } else if ("ApoE" %in% names(merged)) {
      n4 <- stringr::str_count(as.character(merged$ApoE), "4")
    } else {
      n4 <- NA_integer_
    }
    if (!all(is.na(n4))) {
      n4[!(n4 %in% c(0,1,2))] <- NA
      merged$APOE_e4_count <- factor(n4, levels = c(0,1,2))
    }
    
    ## ===== Feature selection via Final_Feature_ID =====
    feat_ids <- unique(na.omit(suppressWarnings(as.integer(map$Final_Feature_ID))))
    feat_cols <- paste0("V", feat_ids)
    exo_cols <- intersect(feat_cols, names(merged))
    message("Found ", length(exo_cols), " mapped feature columns.")
    
    ## ===== Optional imputation: min/2 on features =====
    if (isTRUE(do_impute)) {
      message("Imputing feature NAs with min/2 per column...")
      merged[exo_cols] <- lapply(merged[exo_cols], function(x) {
        if (all(is.na(x))) return(x)
        m <- min(x, na.rm = TRUE)
        x[is.na(x)] <- m / 2
        x
      })
    } else {
      message("Skipping imputation (do_impute = FALSE).")
    }
    
    ## ===== Keep only Sample_IDs starting with 'E' =====
    merged <- merged %>% filter(grepl("^E", Sample_ID))
    
    ## Rename feature columns to include platform prefix to avoid collisions
    old_names <- exo_cols
    new_names <- paste0(platform_name, "_", exo_cols)
    names(merged)[match(old_names, names(merged))] <- new_names
    
    return(list(
      data = merged,
      feature_cols = new_names,
      map = map
    ))
  }
  
  ## ===== Load demographics once =====
  demo <- read.csv(demo_path, check.names = FALSE)
  clean_id <- function(x) toupper(trimws(as.character(x)))
  demo <- demo %>% 
    mutate(Sample_ID = clean_id(Sample_ID)) %>%
    arrange(Sample_ID) %>% 
    distinct(Sample_ID, .keep_all = TRUE)
  
  ## ===== Process both datasets =====
  c18_processed <- process_dataset(met_path_c18, map_path_c18, demo, "c18")
  hilic_processed <- process_dataset(met_path_hilic, map_path_hilic, demo, "hilic")
  
  ## ===== Merge c18 and hilic datasets =====
  message("\n========== Merging c18 and hilic datasets ==========")
  
  # Identify common demographic/outcome columns
  demo_cols <- c("Sample_ID", "ABC", "Braak_Stage", "CERAD", "ADI_NATRANK",
                 "Age_MY", "race", "sex", "edu_cat", "APOE_e4_count", "PMI_MY")
  demo_cols <- demo_cols[demo_cols %in% names(c18_processed$data)]
  
  # Get feature columns only
  c18_features <- c18_processed$feature_cols
  hilic_features <- hilic_processed$feature_cols
  
  # Select columns using base R indexing
  c18_cols_to_keep <- c(demo_cols, c18_features)
  c18_cols_to_keep <- c18_cols_to_keep[c18_cols_to_keep %in% names(c18_processed$data)]
  
  hilic_cols_to_keep <- c("Sample_ID", hilic_features)
  hilic_cols_to_keep <- hilic_cols_to_keep[hilic_cols_to_keep %in% names(hilic_processed$data)]
  
  # Merge datasets
  data2 <- c18_processed$data[, c18_cols_to_keep] %>%
    full_join(
      hilic_processed$data[, hilic_cols_to_keep],
      by = "Sample_ID"
    )
  
  message("Merged dataset dimensions: ", nrow(data2), " rows × ", ncol(data2), " columns")
  message("C18 features: ", length(c18_features))
  message("HILIC features: ", length(hilic_features))
  message("Total features: ", length(c18_features) + length(hilic_features))
  
  ## ===== Reorder columns =====
  all_features <- c(c18_features, hilic_features)
  other_cols <- setdiff(names(data2), c(demo_cols, all_features))
  data2 <- data2[, c(demo_cols, all_features, other_cols)]
  
  ## ===== Create feature-to-group mapping =====
  message("\n========== Creating feature-to-group mapping ==========")
  
  # Check if group column exists in mapping files
  if (!group_column_name %in% names(c18_processed$map)) {
    stop("Column '", group_column_name, "' not found in c18 mapping file. ",
         "Available columns: ", paste(names(c18_processed$map), collapse = ", "))
  }
  if (!group_column_name %in% names(hilic_processed$map)) {
    stop("Column '", group_column_name, "' not found in hilic mapping file. ",
         "Available columns: ", paste(names(hilic_processed$map), collapse = ", "))
  }
  
  # Create mapping for c18
  c18_map_subset <- c18_processed$map[, c("Final_Feature_ID", group_column_name, "CNAME")]
  c18_map_subset$feature_name <- paste0("c18_V", c18_map_subset$Final_Feature_ID)
  c18_map_subset$platform <- "c18"
  names(c18_map_subset)[names(c18_map_subset) == group_column_name] <- "chemical_group"
  
  # Create mapping for hilic
  hilic_map_subset <- hilic_processed$map[, c("Final_Feature_ID", group_column_name, "CNAME")]
  hilic_map_subset$feature_name <- paste0("hilic_V", hilic_map_subset$Final_Feature_ID)
  hilic_map_subset$platform <- "hilic"
  names(hilic_map_subset)[names(hilic_map_subset) == group_column_name] <- "chemical_group"
  
  # Combine mappings
  feature_group_map <- bind_rows(c18_map_subset, hilic_map_subset)
  
  # Clean up group names (remove NAs, trim whitespace)
  feature_group_map <- feature_group_map %>%
    filter(!is.na(chemical_group) & chemical_group != "" & chemical_group != "NA") %>%
    mutate(chemical_group = trimws(as.character(chemical_group)))
  
  # Only keep features that are in our analysis dataset
  feature_group_map <- feature_group_map %>%
    filter(feature_name %in% all_features)
  
  message("Feature-to-group mapping created:")
  group_summary <- feature_group_map %>%
    group_by(chemical_group, platform) %>%
    summarise(n_features = n(), .groups = "drop") %>%
    arrange(chemical_group, platform)
  print(group_summary)
  
  total_groups <- feature_group_map %>%
    pull(chemical_group) %>%
    unique() %>%
    length()
  message("\nTotal unique chemical groups: ", total_groups)
  
  ## ===== Filter out features above configured missingness threshold =====
  message("\n========== Filtering features by missingness threshold ==========")
  
  # missingness_threshold is configured above
  
  # Calculate missingness for each feature
  feature_missingness <- data.frame(
    feature = all_features,
    n_total = nrow(data2),
    n_missing = sapply(data2[, all_features], function(x) sum(is.na(x))),
    stringsAsFactors = FALSE
  )
  
  feature_missingness$pct_missing <- feature_missingness$n_missing / feature_missingness$n_total
  
  # Identify features to keep (below threshold)
  features_to_keep <- feature_missingness %>%
    filter(pct_missing <= missingness_threshold) %>%
    pull(feature)
  
  features_to_remove <- setdiff(all_features, features_to_keep)
  
  message("Features before filtering: ", length(all_features))
  message("Features with >", missingness_threshold * 100, "% missing: ", length(features_to_remove))
  message("Features after filtering: ", length(features_to_keep))
  
  # Show summary by platform
  if (length(features_to_remove) > 0) {
    removed_summary <- data.frame(
      feature = features_to_remove,
      platform = ifelse(grepl("^c18_", features_to_remove), "c18", "hilic")
    ) %>%
      group_by(platform) %>%
      summarise(n_removed = n(), .groups = "drop")
    
    message("\nFeatures removed by platform:")
    print(removed_summary)
  }
  
  # Update all_features list
  all_features <- features_to_keep
  
  # Update feature_group_map to only include retained features
  feature_group_map <- feature_group_map %>%
    filter(feature_name %in% all_features)
  
  # Show updated group summary
  message("\nUpdated feature-to-group mapping after filtering:")
  group_summary_filtered <- feature_group_map %>%
    group_by(chemical_group, platform) %>%
    summarise(n_features = n(), .groups = "drop") %>%
    arrange(chemical_group, platform)
  print(group_summary_filtered)
  
  # Check for groups with too few features
  min_features_per_group <- 2
  groups_with_few_features <- group_summary_filtered %>%
    group_by(chemical_group) %>%
    summarise(total_features = sum(n_features), .groups = "drop") %>%
    filter(total_features < min_features_per_group)
  
  if (nrow(groups_with_few_features) > 0) {
    message("\nWARNING: The following chemical groups have fewer than ", 
            min_features_per_group, " features after filtering:")
    print(groups_with_few_features)
    message("These groups will be skipped in mixture analysis.")
  }
  
  # Update data2 column order with filtered features
  c18_features_filtered <- features_to_keep[grepl("^c18_", features_to_keep)]
  hilic_features_filtered <- features_to_keep[grepl("^hilic_", features_to_keep)]
  
  message("\nC18 features after filtering: ", length(c18_features_filtered))
  message("HILIC features after filtering: ", length(hilic_features_filtered))
  
  # Reorder columns in data2
  other_cols <- setdiff(names(data2), c(demo_cols, all_features))
  data2 <- data2[, c(demo_cols, all_features, other_cols)]
  
  
  ad_markers <- intersect(c("ABC", "Braak_Stage", "CERAD"), names(data2))
  stopifnot(length(ad_markers) > 0)
  
  # Covariate lists for modeling
  covars_num <- c("Age_MY", "ADI_NATRANK", "PMI_MY")
  covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
  for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))
  
  covars_fac <- c("race", "sex", "edu_cat", "APOE_e4_count")
  covars_fac <- covars_fac[covars_fac %in% names(data2)]
  
  ## ===== Function to create quantile-based mixture index =====
  create_mixture_index <- function(data, exposure_cols, n_quantiles = 4) {
    # Convert exposures to quantiles (0 to n_quantiles-1)
    quantile_data <- data[, exposure_cols, drop = FALSE]
    
    for (col in exposure_cols) {
      # Check if column has sufficient variation
      col_values <- quantile_data[[col]]
      unique_vals <- length(unique(col_values[!is.na(col_values)]))
      
      if (unique_vals <= 1) {
        # No variation - assign all to 0
        quantile_data[[col]] <- 0
      } else if (unique_vals < n_quantiles) {
        # Few unique values - use them directly
        quantile_data[[col]] <- as.numeric(factor(col_values, exclude = NA)) - 1
        quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
      } else {
        # Sufficient variation - use quantiles
        breaks <- quantile(col_values, 
                           probs = seq(0, 1, length.out = n_quantiles + 1),
                           na.rm = TRUE)
        
        # Check if breaks are unique
        if (length(unique(breaks)) < length(breaks)) {
          # Breaks not unique - use rank-based approach
          ranks <- rank(col_values, na.last = "keep", ties.method = "average")
          quantile_data[[col]] <- as.numeric(cut(ranks, 
                                                 breaks = n_quantiles,
                                                 include.lowest = TRUE,
                                                 labels = FALSE)) - 1
          quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
        } else {
          # Normal quantile assignment
          quantile_data[[col]] <- as.numeric(cut(col_values, 
                                                 breaks = breaks,
                                                 include.lowest = TRUE,
                                                 labels = FALSE)) - 1
          quantile_data[[col]][is.na(quantile_data[[col]])] <- 0
        }
      }
    }
    
    # Sum across all exposures to create mixture index
    mixture_index <- rowSums(quantile_data, na.rm = TRUE)
    
    return(list(
      index = mixture_index,
      quantile_data = quantile_data
    ))
  }
  
  ## ===== Function to run mixture analysis for one chemical group =====
  run_mixture_for_chemical_group <- function(data_full, feature_map, group_name, outcome, 
                                             covars_num, covars_fac, n_boot, n_quant, seed) {
    
    message("\n========== Running Mixture Analysis for Chemical Group: ", group_name, " ==========")
    
    # Get features for this group
    group_features <- feature_map %>%
      filter(chemical_group == group_name) %>%
      pull(feature_name)
    
    message("Features in this group: ", length(group_features))
    
    if (length(group_features) < 2) {
      warning("Chemical group '", group_name, "' has fewer than 2 features. Skipping.")
      return(NULL)
    }
    
    # Select complete cases for analysis
    analysis_vars <- c(outcome, group_features, covars_num, covars_fac)
    analysis_vars <- unique(analysis_vars[analysis_vars %in% names(data_full)])
    
    data_complete <- data_full[complete.cases(data_full[, analysis_vars]), ]
    
    message("Complete cases: ", nrow(data_complete), " out of ", nrow(data_full))
    
    if (nrow(data_complete) < custom_min_n) {
      warning("Too few complete cases (n=", nrow(data_complete), ") for group ", group_name)
      return(NULL)
    }
    
    # Check for features with zero variance
    feature_vars <- sapply(data_complete[, group_features], function(x) var(x, na.rm = TRUE))
    zero_var_features <- names(feature_vars[feature_vars == 0 | is.na(feature_vars)])
    
    if (length(zero_var_features) > 0) {
      message("Removing ", length(zero_var_features), " features with zero variance")
      group_features <- setdiff(group_features, zero_var_features)
    }
    
    if (length(group_features) < 2) {
      warning("After removing zero-variance features, group '", group_name, 
              "' has fewer than 2 features. Skipping.")
      return(NULL)
    }
    
    message("Features included in mixture: ", length(group_features))
    
    # Create mixture index
    mixture_result <- create_mixture_index(data_complete, group_features, n_quant)
    data_complete$mixture_index <- mixture_result$index
    
    # Build formula with mixture index
    covar_formula <- paste(c(covars_num, covars_fac), collapse = " + ")
    if (covar_formula != "") {
      formula_str <- paste0(outcome, " ~ mixture_index + ", covar_formula)
    } else {
      formula_str <- paste0(outcome, " ~ mixture_index")
    }
    
    message("Formula: ", formula_str)
    
    # Fit main model
    main_model <- try({
      polr(as.formula(formula_str), data = data_complete, Hess = TRUE)
    }, silent = FALSE)
    
    if (inherits(main_model, "try-error")) {
      warning("Main model failed for chemical group ", group_name)
      return(NULL)
    }
    
    # Extract coefficient for mixture index
    main_coef <- coef(main_model)["mixture_index"]
    main_se <- sqrt(diag(vcov(main_model)))["mixture_index"]
    main_or <- exp(main_coef)
    main_ci_low <- exp(main_coef - 1.96 * main_se)
    main_ci_high <- exp(main_coef + 1.96 * main_se)
    main_z <- main_coef / main_se
    main_p <- 2 * pnorm(-abs(main_z))
    
    message("Mixture effect - OR: ", round(main_or, 3), 
            " (95% CI: ", round(main_ci_low, 3), "-", round(main_ci_high, 3), 
            "), p = ", format.pval(main_p, digits = 3))
    
    # Bootstrap for feature weights
    message("Running bootstrap to estimate feature weights (n = ", n_boot, ")...")
    set.seed(seed)
    
    boot_weights <- matrix(NA, nrow = n_boot, ncol = length(group_features))
    colnames(boot_weights) <- group_features
    
    for (b in 1:n_boot) {
      # Bootstrap sample
      boot_idx <- sample(1:nrow(data_complete), nrow(data_complete), replace = TRUE)
      boot_data <- data_complete[boot_idx, ]
      
      # Fit model with each feature individually
      for (feat in group_features) {
        feat_formula <- paste0(outcome, " ~ ", feat)
        if (covar_formula != "") {
          feat_formula <- paste0(feat_formula, " + ", covar_formula)
        }
        
        feat_model <- try({
          polr(as.formula(feat_formula), data = boot_data, Hess = TRUE)
        }, silent = TRUE)
        
        if (!inherits(feat_model, "try-error")) {
          feat_coef <- coef(feat_model)[feat]
          if (!is.na(feat_coef)) {
            boot_weights[b, feat] <- feat_coef
          }
        }
      }
    }
    
    # Calculate mean weights and normalize
    mean_weights <- colMeans(boot_weights, na.rm = TRUE)
    
    # Check if we have valid weights
    if (all(is.na(mean_weights))) {
      warning("All bootstrap weights are NA for group ", group_name, ". Using equal weights.")
      mean_weights <- rep(1, length(group_features))
      names(mean_weights) <- group_features
    }
    
    # Replace any remaining NAs with 0
    mean_weights[is.na(mean_weights)] <- 0
    
    # Normalize weights to sum to 1 (absolute values)
    abs_weights <- abs(mean_weights)
    
    # Handle case where all weights are 0 or NA
    sum_abs <- sum(abs_weights, na.rm = TRUE)
    if (is.na(sum_abs) || sum_abs == 0) {
      normalized_weights <- rep(1/length(mean_weights), length(mean_weights))
      warning("Could not normalize weights for group ", group_name, ". Using equal weights.")
    } else {
      normalized_weights <- abs_weights / sum_abs
    }
    
    # Create weights dataframe
    weights_df <- data.frame(
      mix_name = group_features,
      raw_coef = mean_weights,
      normalized_weight = normalized_weights,
      direction = ifelse(mean_weights > 0, "Positive", "Negative"),
      stringsAsFactors = FALSE
    )
    
    weights_df$chemical_group <- group_name
    weights_df$platform <- ifelse(grepl("^c18_", weights_df$mix_name), "c18", "hilic")
    
    # Merge with chemical names
    weights_df <- weights_df %>%
      left_join(
        feature_map[, c("feature_name", "CNAME", "Final_Feature_ID")],
        by = c("mix_name" = "feature_name")
      )
    
    # Sort by absolute weight
    weights_df <- weights_df %>% arrange(desc(normalized_weight))
    
    message("Top 5 weighted features:")
    print(head(weights_df[, c("mix_name", "CNAME", "normalized_weight", "direction")], 5))
    
    result_list <- list(
      chemical_group = group_name,
      n_samples = nrow(data_complete),
      n_features = length(group_features),
      main_model = main_model,
      mixture_coef = main_coef,
      mixture_se = main_se,
      mixture_or = main_or,
      mixture_ci = c(main_ci_low, main_ci_high),
      mixture_p = main_p,
      weights = weights_df,
      formula = formula_str
    )
    
    return(result_list)
  }
  
  
  write.csv(feature_missingness, file.path(out_dir, "feature_missingness.csv"), row.names=FALSE)
  chemical_groups <- sort(unique(feature_group_map$chemical_group))
  summaries <- list(); weights <- list(); audit <- list()
  for (outcome_var in ad_markers) for (grp in chemical_groups) {
    key <- paste(outcome_var, grp, sep="__")
    tryCatch({
      res <- run_mixture_for_chemical_group(data2, feature_group_map, grp,
                                            outcome_var, covars_num, covars_fac, custom_bootstrap, q_levels, seed_value)
      if (is.null(res)) stop("Model skipped; see console warnings")
      if (any(!is.finite(c(res$mixture_coef, res$mixture_se, res$mixture_p))) || res$mixture_se <= 0)
        stop("Invalid estimate or standard error")
      summaries[[key]] <- data.frame(outcome=outcome_var, chemical_group=grp,
                                     n=res$n_samples, k=res$n_features, beta=res$mixture_coef,
                                     OR=res$mixture_or, CI_low=res$mixture_ci[1], CI_high=res$mixture_ci[2],
                                     se=res$mixture_se, p.value=res$mixture_p, row.names=NULL)
      weights[[key]] <- mutate(res$weights, outcome=outcome_var,
                               signed_weight=ifelse(direction=="Positive", normalized_weight, -normalized_weight))
      audit[[key]] <- data.frame(outcome=outcome_var, chemical_group=grp, status="OK")
    }, error=function(e) {
      audit[[key]] <<- data.frame(outcome=outcome_var, chemical_group=grp, status=conditionMessage(e))
      message(key, ": ", conditionMessage(e))
    })
  }
  write.csv(bind_rows(audit), file.path(out_dir, "model_audit.csv"), row.names=FALSE)
  if (!length(summaries)) stop("No successful custom mixture models")
  summary_tbl <- bind_rows(summaries) %>% group_by(outcome) %>%
    mutate(p_adj_BH=p.adjust(p.value, method="BH")) %>% ungroup()
  weights_tbl <- bind_rows(weights)
  write.csv(summary_tbl, file.path(out_dir, "custom_mixture_summary.csv"), row.names=FALSE)
  write.csv(weights_tbl, file.path(out_dir, "custom_component_weights.csv"), row.names=FALSE)
  p <- ggplot(summary_tbl, aes(x=OR, y=chemical_group)) +
    geom_vline(xintercept=1, linetype=2) +
    geom_segment(aes(x=CI_low, xend=CI_high, yend=chemical_group)) + geom_point() +
    facet_wrap(~outcome) + scale_x_log10() + theme_bw() +
    labs(x="OR per one-unit increase in summed quantile index (95% CI)", y="Chemical group")
  ggsave(file.path(out_dir,"custom_mixture_forest.pdf"), p, width=12,height=5)
  for (yy in unique(weights_tbl$outcome)) {
    w <- filter(weights_tbl, outcome==yy) %>%
      mutate(label=paste0(ifelse(is.na(CNAME)|CNAME=="",mix_name,CNAME)," [",mix_name,"]"))
    p <- ggplot(w, aes(x=signed_weight,y=reorder(label,signed_weight),fill=direction)) +
      geom_col() + geom_vline(xintercept=0) + facet_wrap(~chemical_group,scales="free_y") +
      theme_bw() + labs(x="Normalized signed single-chemical association (not mixture contribution)",y=NULL)
    ggsave(file.path(out_dir,paste0("custom_weights_",yy,".pdf")),p,width=13,height=10)
  }
  return(summary_tbl)
}

# B. Previously working Qgcomp sensitivity analysis ------------------------
run_qgcomp_analysis <- function() {
  # 1. Configuration ----------------------------------------------------------
  input_dir <- file.path(project_root, '1_Input_dataset', '6_qcomp_group')
  output_root <- file.path(run_dir, 'qgcomp_continuous')
  do_impute <- qgcomp_do_impute
  min_n <- qgcomp_min_n
  min_features <- 2L
  run_bootstrap <- run_qgcomp_bootstrap
  B_boot <- qgcomp_bootstrap
  outcomes <- c('ABC_num', 'Braak_Stage_num', 'CERAD_num')
  covars_num <- c('Age_MY', 'ADI_NATRANK', 'PMI_MY')
  covars_fac <- c('race', 'sex', 'edu_cat', 'APOE_e4_count')
  covars <- c(covars_num, covars_fac)
  stopifnot(q_levels >= 2, missingness_threshold >= 0, missingness_threshold <= 1)
  out_dir <- output_root
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  set.seed(seed_value)
  
  # 2. Read and harmonize data -------------------------------------------------
  read_input <- function(name) read.csv(file.path(input_dir, name), check.names = FALSE)
  clean_id <- function(x) toupper(trimws(as.character(x)))
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  check_cols <- function(d, required, label) {
    absent <- setdiff(required, names(d))
    if (length(absent)) stop(label, ': missing columns: ', paste(absent, collapse = ', '))
  }
  check_ids <- function(d, label) {
    if (anyDuplicated(d$Sample_ID)) stop(label, ': duplicate Sample_ID values; resolve before joining.')
  }
  demo <- read_input('Cleaned_data_demographics.csv')
  check_cols(demo, 'Sample_ID', 'Demographics')
  demo$Sample_ID <- clean_id(demo$Sample_ID)
  demo <- demo %>% filter(!is.na(Sample_ID), grepl('^E', Sample_ID)) %>% distinct()
  check_ids(demo, 'Demographics')
  # Preserve original genotype parsing but validate count and missing genotype.
  geno_col <- intersect(c('APOE_FINAL', 'ApoE'), names(demo))
  if (length(geno_col)) {
    genotype <- trimws(as.character(demo[[geno_col[1]]]))
    valid <- !is.na(genotype) & str_detect(genotype, '^[^0-9]*[234][^0-9]*[234][^0-9]*$')
    n4 <- ifelse(valid, str_count(genotype, '4'), NA_integer_)
    demo$APOE_e4_count <- factor(n4, levels = 0:2)
  }
  check_cols(demo, c(outcomes, covars), 'Demographics')
  demo$race <- factor(ifelse(trimws(as.character(demo$race)) %in% c('White','Black'),
                             trimws(as.character(demo$race)), NA_character_), levels=c('White','Black'))
  for (v in c(outcomes, covars_num)) demo[[v]] <- num(demo[[v]])
  for (v in covars_fac) demo[[v]] <- factor(demo[[v]])
  for (v in c(outcomes, covars_num)) demo[[v]][!is.finite(demo[[v]])] <- NA_real_
  for (v in outcomes) {
    allowed <- if (v == 'Braak_Stage_num') 0:6 else 0:3
    if (any(!is.na(demo[[v]]) & !demo[[v]] %in% allowed)) stop('Unexpected outcome coding: ', v)
  }
  
  process_platform <- function(platform) {
    met <- read_input(paste0('Cleaned_data_for_MWAS_', platform, '.csv'))
    map <- read_input(paste0('Chemical_Feature_Mapping_', platform, '.csv'))
    check_cols(met, 'Sample_ID', platform)
    check_cols(map, c('Final_Feature_ID', 'CNAME', 'Group'), paste(platform, 'mapping'))
    met$Sample_ID <- clean_id(met$Sample_ID)
    met <- met %>% filter(!is.na(Sample_ID), grepl('^E', Sample_ID))
    check_ids(met, platform)
    # Ignore duplicate headers in unused mapping metadata; never guess among
    # conflicting duplicates of a required column.
    required_map <- c('Final_Feature_ID', 'CNAME', 'Group')
    map_clean <- lapply(required_map, function(nm) {
      idx <- which(names(map) == nm)
      x <- map[[idx[1L]]]
      if (length(idx) > 1L) {
        if (!all(vapply(idx[-1L], function(j) identical(as.character(x), as.character(map[[j]])), logical(1))))
          stop(platform, ': conflicting duplicate mapping column: ', nm)
        message(platform, ': identical duplicate mapping column collapsed: ', nm)
      }
      x
    })
    names(map_clean) <- required_map
    map_clean <- as.data.frame(map_clean, stringsAsFactors = FALSE)
    mapping <- map_clean %>% transmute(Final_Feature_ID = suppressWarnings(as.integer(as.character(Final_Feature_ID))),
                                       CNAME = as.character(CNAME), chemical_group = trimws(as.character(Group)), platform = platform) %>%
      filter(!is.na(Final_Feature_ID), !is.na(chemical_group), !chemical_group %in% c('', 'NA')) %>%
      mutate(original_feature = paste0('V', Final_Feature_ID),
             feature = paste0(platform, '_', original_feature)) %>%
      filter(original_feature %in% names(met)) %>% distinct()
    # One feature may not be counted twice due to repeated mapping rows.
    if (anyDuplicated(mapping$feature)) stop(platform, ': ambiguous feature mapping; resolve repeated feature IDs.')
    selected <- met[, c('Sample_ID', mapping$original_feature), drop = FALSE]
    names(selected) <- c('Sample_ID', mapping$feature)
    for (v in mapping$feature) {
      original <- selected[[v]]
      selected[[v]] <- num(original)
      if (any(!is.na(original) & is.na(selected[[v]]) & trimws(as.character(original)) != ''))
        stop('Non-numeric intensities: ', v)
      selected[[v]][!is.finite(selected[[v]])] <- NA_real_
    }
    list(data = selected, map = mapping)
  }
  c18 <- process_platform('c18')
  hilic <- process_platform('hilic')
  feature_map <- bind_rows(c18$map, hilic$map)
  # Full join as in earlier mixture scripts; demographics joined once for both platforms.
  data2 <- full_join(c18$data, hilic$data, by = 'Sample_ID') %>%
    left_join(demo[, c('Sample_ID', outcomes, covars), drop=FALSE], by='Sample_ID')
  features <- feature_map$feature
  if (!length(features)) stop('No mapped chemical features found.')
  
  # 3. Missingness screen BEFORE optional imputation -------------------------
  feature_map$missing_fraction <- vapply(features, function(v) mean(is.na(data2[[v]])), numeric(1))
  feature_map$retained <- feature_map$missing_fraction <= missingness_threshold
  write.csv(feature_map, file.path(out_dir, 'feature_missingness.csv'), row.names=FALSE)
  feature_map <- feature_map %>% filter(retained)
  if (do_impute) {
    # Only valid for positive untransformed intensities. Includes platform-level missing values;
    # inspect these separately before enabling imputation.
    for (v in feature_map$feature) {
      x <- data2[[v]]
      if (any(x <= 0, na.rm=TRUE)) stop('Minimum/2 imputation requires positive intensities: ', v)
      if (any(is.finite(x))) x[is.na(x)] <- min(x, na.rm=TRUE)/2
      data2[[v]] <- x
    }
  }
  
  # 4. Qgcomp per outcome and group -------------------------------------------
  # Explicitly screen ties: qgcomp requires distinct quantile cutpoints.
  # Do not silently jitter ties or change the number of quantiles.
  valid_quantiles <- function(x) {
    if (length(unique(x)) < q_levels) return(FALSE)
    cuts <- quantile(x, probs=seq(0,1,length.out=q_levels+1), names=FALSE)
    length(unique(cuts)) == length(cuts)
  }
  results <- list(); weights <- list(); models <- list(); audit <- list()
  extract_effect <- function(fit, bootstrap=FALSE) {
    psi <- as.numeric(fit$psi); variance <- as.numeric(fit$var.psi)
    if (length(psi)!=1L || length(variance)!=1L || !is.finite(psi) || !is.finite(variance) || variance <= 0)
      stop('Invalid mixture coefficient or variance.')
    se <- sqrt(variance)
    # t inference for the additive Gaussian model; normal approximation for bootstrap SE.
    df <- df.residual(fit$fit)
    crit <- if (bootstrap) qnorm(.975) else qt(.975, df)
    p <- if (bootstrap) 2*pnorm(-abs(psi/se)) else 2*pt(-abs(psi/se), df)
    c(beta=psi, se=se, CI_low=psi-crit*se, CI_high=psi+crit*se, p.value=p)
  }
  for (yy in outcomes) for (grp in sort(unique(feature_map$chemical_group))) {
    key <- paste(yy, grp, sep='__')
    candidate <- unique(feature_map$feature[feature_map$chemical_group == grp])
    n_complete <- NA_integer_; excluded <- character(); used <- candidate
    tryCatch({
      if (length(candidate) < min_features) stop('Too few retained features.')
      # Screen on the shared complete-case sample, then retain that sample even if
      # a tied/constant feature is excluded, to keep the estimand/sample explicit.
      d <- data2[, c(yy, covars, candidate), drop=FALSE]
      d <- droplevels(d[complete.cases(d), , drop=FALSE])
      n_complete <- nrow(d)
      if (n_complete < min_n) stop('Too few complete cases.')
      used <- candidate[vapply(candidate, function(v) valid_quantiles(d[[v]]), logical(1))]
      excluded <- setdiff(candidate, used)
      if (length(used) < min_features) stop('Too few features with distinct quantile cutpoints.')
      if (sd(d[[yy]]) == 0) stop('Constant outcome.')
      if (any(vapply(d[covars_fac], nlevels, integer(1)) < 2)) stop('A categorical covariate has fewer than two levels.')
      fml <- reformulate(c(used, covars), response=yy)
      # Check model rank on quantized data before fitting.
      qd <- qgcomp::quantize(d, expnms=used, q=q_levels)$data
      mm <- model.matrix(fml, data=qd)
      if (qr(mm)$rank < ncol(mm) || nrow(mm) <= ncol(mm)) stop('Rank deficient model or insufficient residual degrees of freedom.')
      fit <- qgcomp::qgcomp.glm.noboot(f=fml, expnms=used, data=d, q=q_levels, family=gaussian())
      eff <- extract_effect(fit)
      row <- data.frame(outcome=yy, chemical_group=grp, n=n_complete, k=length(used),
                        q=q_levels, method='noboot', as.list(eff), check.names=FALSE)
      co <- coef(fit$fit)[used]
      if (any(!is.finite(co)) || !isTRUE(all.equal(sum(unname(co)), unname(eff['beta']), tolerance=1e-6)))
        stop('Joint coefficient check failed.')
      # Direction-specific normalization: positive and negative magnitudes each sum to 1.
      direction <- ifelse(co > 0, 'Positive', ifelse(co < 0, 'Negative', 'Zero'))
      w <- setNames(rep(0, length(co)), names(co))
      if (any(co>0)) w[co>0] <- co[co>0]/sum(co[co>0])
      if (any(co<0)) w[co<0] <- abs(co[co<0])/sum(abs(co[co<0]))
      weights[[key]] <- data.frame(outcome=yy, chemical_group=grp, feature=names(co),
                                   coefficient=unname(co), direction=unname(direction), weight=unname(w),
                                   signed_weight=unname(w*sign(co)), n=n_complete) %>%
        left_join(feature_map[,c('feature','CNAME','platform','Final_Feature_ID')], by='feature')
      results[[key]] <- row; models[[key]] <- fit
      audit[[key]] <- data.frame(outcome=yy, chemical_group=grp, n=n_complete,
                                 candidate_k=length(candidate), used_k=length(used), excluded=paste(excluded, collapse=';'), status='OK')
      if (run_bootstrap) {
        tryCatch({
          bfit <- qgcomp::qgcomp.glm.boot(f=fml, expnms=used, data=d, q=q_levels,
                                          family=gaussian(), B=B_boot, seed=seed_value)
          beff <- extract_effect(bfit, bootstrap=TRUE)
          results[[paste0(key,'__boot')]] <- data.frame(outcome=yy, chemical_group=grp,
                                                        n=n_complete, k=length(used), q=q_levels, method='boot', as.list(beff), check.names=FALSE)
          models[[paste0(key,'__boot')]] <- bfit
        }, error=function(e) {
          audit[[key]]$status <<- paste('OK; bootstrap failed:', conditionMessage(e))
        })
      }
    }, error=function(e) {
      audit[[key]] <<- data.frame(outcome=yy, chemical_group=grp, n=n_complete,
                                  candidate_k=length(candidate), used_k=length(used), excluded=paste(excluded, collapse=';'),
                                  status=conditionMessage(e))
      message(key, ': ', conditionMessage(e))
    })
  }
  
  # 5. Export results ---------------------------------------------------------
  audit_tbl <- bind_rows(audit)
  write.csv(audit_tbl, file.path(out_dir,'model_audit.csv'), row.names=FALSE)
  if (!length(results)) stop('No successful fits. Inspect model_audit.csv.')
  summary_tbl <- bind_rows(results) %>% group_by(outcome, method) %>%
    mutate(p_adj_BH=p.adjust(p.value, method='BH')) %>% ungroup()
  weights_tbl <- bind_rows(weights)
  write.csv(summary_tbl, file.path(out_dir,'qgcomp_mixture_summary.csv'), row.names=FALSE)
  write.csv(weights_tbl, file.path(out_dir,'qgcomp_component_weights.csv'), row.names=FALSE)
  # Model objects can contain participant-level data. Keep local; do not upload publicly.
  # saveRDS(models, file.path(out_dir,'qgcomp_models.rds'))
  writeLines(capture.output(sessionInfo()), file.path(out_dir,'session_info.txt'))
  
  # 6. Figures ----------------------------------------------------------------
  group_names <- c('1'='Dietary amino acids & peptides', '2'='Dietary lipids & nutrients',
                   '3'='Plant / phenolic / carbohydrate metabolites', '4'='Environmental xenobiotics',
                   '5'='Drug / Dietary Stimulants')
  label_group <- function(x) ifelse(x %in% names(group_names), unname(group_names[x]), x)
  plot_df <- summary_tbl %>% filter(method=='noboot') %>% mutate(group_label=label_group(chemical_group))
  p1 <- ggplot(plot_df,aes(x=beta,y=group_label)) + geom_vline(xintercept=0,linetype=2) +
    geom_segment(aes(x=CI_low,xend=CI_high,y=group_label,yend=group_label)) + geom_point(size=2.5) +
    facet_wrap(~outcome,scales='free_x') + theme_bw() +
    labs(x='Change in neuropathology score per joint one-quartile increase (95% CI)',y=NULL)
  ggsave(file.path(out_dir,'qgcomp_mixture_forest.pdf'),p1,width=12,height=5)
  for (yy in outcomes) {
    wplot <- weights_tbl %>% filter(outcome==yy) %>% mutate(group_label=label_group(chemical_group),
                                                            label=paste0(ifelse(is.na(CNAME)|CNAME=='',feature,CNAME),' [',feature,']'))
    if (!nrow(wplot)) next
    p2 <- ggplot(wplot,aes(x=signed_weight,y=reorder(label,signed_weight),fill=direction)) +
      geom_col() + geom_vline(xintercept=0) + facet_wrap(~group_label,scales='free_y',ncol=2) +
      scale_fill_manual(values=c(Positive='#E74C3C',Negative='#3498DB',Zero='grey70')) +
      theme_bw() + labs(x='Directional weight (normalized separately by sign)',y=NULL)
    ggsave(file.path(out_dir,paste0('qgcomp_weights_',yy,'.pdf')),p2,width=13,height=10)
  }
  print(summary_tbl)
  message('Results saved to: ',out_dir)
  
  return(summary_tbl)
}

# C. Run both independently and compare direction / nominal significance ----
run_one <- function(fun, label) {
  tryCatch(fun(), error=function(e) {
    message(label, " failed: ", conditionMessage(e))
    writeLines(conditionMessage(e), file.path(run_dir, paste0(label,"_error.txt")))
    NULL
  })
}
custom <- if (run_custom) run_one(run_custom_analysis, "custom") else NULL
qg <- if (run_qgcomp) run_one(run_qgcomp_analysis, "qgcomp") else NULL
if (!is.null(custom) && !is.null(qg)) {
  a <- custom %>% transmute(outcome, chemical_group=as.character(chemical_group),
                            custom_n=n, custom_k=k, custom_OR=OR, custom_CI_low=CI_low, custom_CI_high=CI_high,
                            custom_p=p.value, custom_FDR=p_adj_BH, custom_direction=sign(beta))
  b <- qg %>% filter(method=="noboot") %>%
    transmute(outcome=sub("_num$","",outcome), chemical_group=as.character(chemical_group),
              qgcomp_n=n, qgcomp_k=k, qgcomp_beta=beta, qgcomp_CI_low=CI_low,
              qgcomp_CI_high=CI_high, qgcomp_p=p.value, qgcomp_FDR=p_adj_BH,
              qgcomp_direction=sign(beta))
  comparison <- full_join(a,b,by=c("outcome","chemical_group")) %>%
    mutate(same_direction=custom_direction==qgcomp_direction,
           same_nominal_significance=(custom_p<0.05)==(qgcomp_p<0.05),
           same_FDR_significance=(custom_FDR<0.05)==(qgcomp_FDR<0.05),
           same_n_and_k=(custom_n==qgcomp_n)&(custom_k==qgcomp_k))
  write.csv(comparison,file.path(run_dir,"mixture_method_comparison.csv"),row.names=FALSE)
  print(comparison)
}
message("Combined analysis output: ",run_dir)
if ((run_custom && is.null(custom)) || (run_qgcomp && is.null(qg)))
  warning("At least one requested analysis failed; inspect the error and audit files.")
