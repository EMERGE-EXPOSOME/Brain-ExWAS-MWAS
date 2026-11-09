library(dplyr)
library(stringr)
library(MASS)
library(metapone)

###=====Step 1: Load all data and identify exogenous/duplicate features====###
columns <- c("c18","hilic")

# Storage for all data
data_list <- list()
map_list <- list()
sig_exo_raw_list <- list()  # Store significant exposure lists
all_exo_cols <- character(0)  # Collect ALL exogenous features from both platforms
all_rep_cols <- character(0)  # Collect ALL duplicate features from both platforms

for (column in columns) {
  load(paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/Main_",column,"_notimputed.RData"))
  data_list[[column]] <- data2
  
  # Load significant exposures (replaces the old results_list)
  sig_exo_raw_list[[column]] <- read.csv(paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/Significant_Exo_",column,".csv"))
  
  map_list[[column]] <- read.csv(paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/Chemical_Feature_Mapping_",column,".csv"))
  
  # Identify exogenous features from this platform
  exo_ids  <- unique(na.omit(suppressWarnings(as.integer(map_list[[column]]$Final_Feature_ID))))
  exo_cols <- paste0("V", exo_ids)
  all_exo_cols <- unique(c(all_exo_cols, exo_cols))
  
  # Identify duplicate m/z features from this platform
  dup_path <- paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/RepeatedFeature_mz_",column,".csv")
  rep_ids  <- read.csv(dup_path, check.names = FALSE)$Feature_ID
  rep_ids  <- unique(na.omit(suppressWarnings(as.integer(rep_ids))))
  rep_cols <- paste0("V", rep_ids)
  all_rep_cols <- unique(c(all_rep_cols, rep_cols))
  
  message("Platform ", column, " - Exogenous features identified: ", length(exo_cols))
  message("Platform ", column, " - Duplicate m/z features identified: ", length(rep_cols))
}

message("\n=== Summary of features to remove ===")
message("Total unique exogenous features (across both platforms): ", length(all_exo_cols))
message("Total unique duplicate m/z features (across both platforms): ", length(all_rep_cols))

# Features to remove from both datasets
features_to_remove <- unique(c(all_exo_cols, all_rep_cols))
message("Total features to remove from both datasets: ", length(features_to_remove))

###=====Step 2: Create clean datasets for BOTH platforms====###
clean_data_list <- list()
mwas_cols_list <- list()

for (column in columns) {
  # All V* feature columns in this platform
  all_feat_cols <- grep("^V\\d+$", names(data_list[[column]]), value = TRUE)
  
  # Features present in this dataset that need to be removed
  features_to_remove_in <- intersect(features_to_remove, names(data_list[[column]]))
  
  # Clean MWAS outcome features
  mwas_cols <- setdiff(all_feat_cols, features_to_remove_in)
  mwas_cols_list[[column]] <- mwas_cols
  
  message("\n=== Platform: ", column, " ===")
  message("Total V* features in original data: ", length(all_feat_cols))
  message("Features removed: ", length(features_to_remove_in))
  message("Clean MWAS outcome features remaining: ", length(mwas_cols))
  
  # Build clean dataset
  keep_first <- intersect(c("Sample_ID","ABC","Braak_Stage","CERAD",
                            "Age_MY","race","sex","Education_cat","APOE_e4_count","PMI_MY",
                            "Age_at_Death_Bx", "Year_of_Death", "ADI_NATRANK"),
                          names(data_list[[column]]))
  
  clean_data <- data_list[[column]][, c(keep_first, mwas_cols), drop = FALSE]
  clean_data_list[[column]] <- clean_data
  
  # Save clean dataset
  clean_path <- paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/Main_",column,"_clean.csv")
  write.csv(clean_data, clean_path, row.names = FALSE)
  message("Clean dataset saved to: ", clean_path)
}

###=====Step 3: Prepare covariates====###
covars_num <- intersect(c("Age_MY","PWI_MY", "ADI_NATRANK"),
                        names(data_list[["c18"]]))
covars_fac <- intersect(c("race","sex","Education_cat","APOE_e4_count"),
                        names(data_list[["c18"]]))

for (column in columns) {
  for (v in covars_num) {
    data_list[[column]][[v]] <- suppressWarnings(as.numeric(data_list[[column]][[v]]))
    clean_data_list[[column]][[v]] <- suppressWarnings(as.numeric(clean_data_list[[column]][[v]]))
  }
  for (v in covars_fac) {
    data_list[[column]][[v]] <- factor(data_list[[column]][[v]])
    clean_data_list[[column]][[v]] <- factor(clean_data_list[[column]][[v]])
  }
}

###=====Step 4: Process significant exogenous exposures====###
sig_exo_list <- list()

for (exp_platform in columns) {
  
  sig_exo_raw <- sig_exo_raw_list[[exp_platform]]
  
  # Verify required columns exist
  required_cols <- c("CNAME", "Final_Feature_ID", "Significant")
  if (!all(required_cols %in% names(sig_exo_raw))) {
    stop("Significant_Exo_", exp_platform, ".csv must contain columns: ", paste(required_cols, collapse = ", "),
         "\nFound columns: ", paste(names(sig_exo_raw), collapse = ", "))
  }
  
  # Filter for significant exposures only (Significant == 1)
  sig_exo_raw <- sig_exo_raw %>% 
    dplyr::filter(Significant == 1)
  
  cat("Significant exposures for", exp_platform, ":", nrow(sig_exo_raw), "\n")
  
  # Match with mapping file to get mz values
  sig_exo <- sig_exo_raw %>%
    dplyr::left_join(map_list[[exp_platform]] %>% 
                       dplyr::select(CNAME, Final_Feature_ID, mz) %>%
                       dplyr::distinct(),
                     by = c("CNAME" = "CNAME", "Final_Feature_ID" = "Final_Feature_ID")) %>%
    dplyr::mutate(Final_Feature_ID = as.integer(Final_Feature_ID)) %>%
    dplyr::mutate(feature = paste0("V", Final_Feature_ID)) %>%
    dplyr::filter(feature %in% names(data_list[[exp_platform]])) %>%
    dplyr::select(feature, Final_Feature_ID, CNAME, mz, Significant) %>%
    dplyr::distinct()
  
  sig_exo_list[[exp_platform]] <- sig_exo
  
  # Save exposure mapping
  exposure_path <- paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/Selected_Exposures_",exp_platform,".csv")
  write.csv(sig_exo, exposure_path, row.names = FALSE)
  
  cat("Successfully matched to features in data:", nrow(sig_exo), "\n")
  cat("Saved to:", exposure_path, "\n\n")
}

###=====Step 5: Helper function for MWAS====###
run_one_exposure <- function(exposure, outcomes, df_exposure, df_outcome, cov_num, cov_fac) {
  rows <- vector("list", length(outcomes)); k <- 0L
  rhs_parts <- c(exposure,
                 if (length(cov_num)) paste0("scale(", cov_num, ")"),
                 cov_fac)
  
  for (out in outcomes) {
    # Merge exposure data with outcome data by Sample_ID
    vars_exp <- unique(c("Sample_ID", exposure, cov_num, cov_fac))
    vars_out <- unique(c("Sample_ID", out))
    
    df_exp_sub <- df_exposure[, vars_exp, drop = FALSE]
    df_out_sub <- df_outcome[, vars_out, drop = FALSE]
    
    # Merge
    d <- merge(df_exp_sub, df_out_sub, by = "Sample_ID", all = FALSE)
    
    # Complete cases
    vars_all <- unique(c(out, exposure, cov_num, cov_fac))
    cc <- stats::complete.cases(d[, vars_all, drop = FALSE])
    d <- d[cc, vars_all, drop = FALSE]
    
    if (nrow(d) < 10) next
    if (!is.numeric(d[[out]]))  d[[out]]  <- suppressWarnings(as.numeric(d[[out]]))
    if (!is.numeric(d[[exposure]])) d[[exposure]] <- suppressWarnings(as.numeric(d[[exposure]]))
    if (sd(d[[out]],  na.rm=TRUE) == 0) next
    if (sd(d[[exposure]], na.rm=TRUE) == 0) next
    
    fml <- stats::as.formula(paste(out, "~", paste(rhs_parts, collapse = " + ")))
    fit <- try(stats::lm(fml, data = d), silent = TRUE)
    if (inherits(fit, "try-error")) next
    
    sm <- summary(fit); co <- try(coef(sm), silent = TRUE)
    if (inherits(co, "try-error") || !(exposure %in% rownames(co))) next
    
    beta <- co[exposure, "Estimate"]
    se   <- co[exposure, "Std. Error"]
    p    <- co[exposure, "Pr(>|t|)"]
    r2   <- sm$r.squared
    f_value <- if (!is.null(sm$fstatistic)) sm$fstatistic[1] else NA_real_
    
    k <- k + 1L
    rows[[k]] <- data.frame(
      exposure = exposure,
      outcome  = out,
      beta     = beta,
      se       = se,
      p.value  = p,
      R2       = r2,
      F.stat   = f_value,
      n        = nrow(d),
      stringsAsFactors = FALSE
    )
  }
  dplyr::bind_rows(rows)
}

###=====Step 6: Run MWAS - Separate CSV for each exposure × outcome platform====###
# Create output directory for individual chemical results
output_dir <- "C:/Working/ADRD/Exogeous/5_development/4_WMAS/2_Output/Individual_Chemicals/"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

for (exp_platform in columns) {
  
  cat("\n\n========================================\n")
  cat("Processing exposures from platform:", exp_platform, "\n")
  cat("========================================\n")
  
  sig_exo <- sig_exo_list[[exp_platform]]
  
  # Loop through each individual exposure
  for (i in seq_len(nrow(sig_exo))) {
    exo <- sig_exo$feature[i]
    cname <- sig_exo$CNAME[i]
    final_feature_id <- sig_exo$Final_Feature_ID[i]
    
    # Create a safe filename from chemical name
    safe_cname <- gsub("[^A-Za-z0-9_-]", "_", cname)
    safe_cname <- substr(safe_cname, 1, 50)  # Limit length
    
    cat("\n>>> Processing exposure", i, "/", nrow(sig_exo), ":", exo, "(", cname, ")\n")
    
    # Test this single exposure against outcomes in BOTH platforms
    for (out_platform in columns) {
      
      cat("  - Testing against", out_platform, "outcomes...\n")
      
      # Check if exposure exists in the exposure platform data
      if (!(exo %in% names(data_list[[exp_platform]]))) {
        cat("    Warning: Exposure", exo, "not found in", exp_platform, "data. Skipping.\n")
        next
      }
      
      tab <- run_one_exposure(exposure = exo,
                              outcomes = mwas_cols_list[[out_platform]],
                              df_exposure = data_list[[exp_platform]],
                              df_outcome = clean_data_list[[out_platform]],
                              cov_num = covars_num,
                              cov_fac = covars_fac)
      
      if (nrow(tab) > 0) {
        tab$Final_Feature_ID_exposure <- final_feature_id
        tab$CNAME_exposure            <- cname
        tab$exposure_platform         <- exp_platform
        tab$outcome_platform          <- out_platform
        tab$p_adj_BH                  <- p.adjust(tab$p.value, method = "BH")
        tab$Final_Feature_ID_outcome  <- as.integer(sub("^V","", tab$outcome))
        
        # Sort results
        tab <- tab %>% dplyr::arrange(p_adj_BH, p.value)
        
        # Save with descriptive filename: exposure_platform_exoID_chemicalname_vs_outcomeplatform.csv
        output_filename <- paste0(exp_platform, "_", exo, "_", safe_cname, "_vs_", out_platform, ".csv")
        output_path <- paste0(output_dir, output_filename)
        
        write.csv(tab, output_path, row.names = FALSE)
        cat("    Saved:", output_filename, "(", nrow(tab), "associations )\n")
      } else {
        cat("    No results for this combination\n")
      }
    }
  }
}

cat("\n\n========================================\n")
cat("MWAS analysis complete!\n")
cat("Individual chemical results saved to:", output_dir, "\n")
cat("========================================\n")

###=====Step 7: Match mz and rt to MWAS results====###
cat("\n\n========================================\n")
cat("Matching m/z and retention time data...\n")
cat("========================================\n")

pathway_dir <- "C:/Working/ADRD/Exogeous/5_development/4_WMAS/3_Pathway_Enrichment/Individual_Chemicals/"
if (!dir.exists(pathway_dir)) {
  dir.create(pathway_dir, recursive = TRUE)
}

# Get all MWAS result files
mwas_files <- list.files(output_dir, pattern = "\\.csv$", full.names = TRUE)

for (mwas_file in mwas_files) {
  file_name <- basename(mwas_file)
  cat("\n>>> Processing:", file_name, "\n")
  
  # Read MWAS results
  mwas <- read.csv(mwas_file)
  
  # Determine outcome platform from filename or from data
  if ("outcome_platform" %in% names(mwas)) {
    out_platform <- unique(mwas$outcome_platform)[1]
  } else {
    # Extract from filename: {exp_platform}_{feature}_{chemical}_vs_{out_platform}.csv
    parts <- strsplit(file_name, "_vs_")[[1]]
    if (length(parts) >= 2) {
      out_platform <- sub("\\.csv$", "", parts[2])
    } else {
      cat("  Warning: Could not determine outcome platform. Skipping.\n")
      next
    }
  }
  
  cat("  Outcome platform:", out_platform, "\n")
  
  # Load metabolomics data with m/z and retention time
  metab_file <- paste0("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/log2.transformed.metabolomics_", 
                       out_platform, ".csv")
  
  if (!file.exists(metab_file)) {
    cat("  Warning: Metabolomics file not found:", metab_file, "\n")
    next
  }
  
  metab <- read.csv(metab_file)
  
  # Select only the columns needed
  metab_subset <- metab[, c("Feature_ID", "mz", "time")]
  
  # Convert outcome to numeric Feature_ID if needed
  if ("outcome" %in% names(mwas)) {
    mwas$outcome_feature_id <- as.integer(sub("^V", "", mwas$outcome))
  } else if ("Final_Feature_ID_outcome" %in% names(mwas)) {
    mwas$outcome_feature_id <- mwas$Final_Feature_ID_outcome
  } else {
    cat("  Warning: Cannot find outcome feature ID column. Skipping.\n")
    next
  }
  
  # Merge the datasets
  merged <- merge(mwas, metab_subset, 
                  by.x = "outcome", 
                  by.y = "Feature_ID", 
                  all.x = TRUE)
  
  # Save merged file
  output_name <- sub("\\.csv$", "_with_mz_rt.csv", file_name)
  output_path <- paste0(pathway_dir, output_name)
  write.csv(merged, output_path, row.names = FALSE)
  
  cat("  Saved:", output_name, "\n")
}

cat("\n========================================\n")
cat("m/z and rt matching complete!\n")
cat("Files saved to:", pathway_dir, "\n")
cat("========================================\n")

###=====Step 8: Run metapone pathway enrichment analysis====###
cat("\n\n========================================\n")
cat("Running metapone pathway enrichment...\n")
cat("========================================\n")

# Load pathway annotations
pa <- readRDS("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/pa_human.rds")
data("hmdbCompMZ")
pa <- pa %>% filter(flag == 1) # level-1 list

# Set parameters
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")
p_thres <- 0.05
n_permu <- 1000

# Get all merged files with mz/rt
merged_files <- list.files(pathway_dir, pattern = "_with_mz_rt\\.csv$", full.names = TRUE)

cat("Found", length(merged_files), "files to process\n")

# Create directory for metapone results
metapone_dir <- "C:/Working/ADRD/Exogeous/5_development/4_WMAS/3_Pathway_Enrichment/Metapone_Results/"
if (!dir.exists(metapone_dir)) {
  dir.create(metapone_dir, recursive = TRUE)
}

# Process each chemical file
for (file_path in merged_files) {
  file_name <- basename(file_path)
  cat("\n>>> Running metapone for:", file_name, "\n")
  
  # Extract info from filename
  base_name <- sub("_with_mz_rt\\.csv$", "", file_name)
  
  # Determine mode based on outcome platform
  # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_with_mz_rt.csv
  parts <- strsplit(base_name, "_vs_")[[1]]
  out_platform <- parts[2]
  
  # Set mode based on platform
  # C18 = negative mode, HILIC = positive mode
  if (out_platform == "c18") {
    mode <- "neg"
    cat("  Outcome platform: C18 -> Using NEGATIVE mode\n")
  } else if (out_platform == "hilic") {
    mode <- "pos"
    cat("  Outcome platform: HILIC -> Using POSITIVE mode\n")
  } else {
    cat("  Warning: Unknown platform:", out_platform, ". Skipping.\n")
    next
  }
  
  # Read the data
  tryCatch({
    df <- read.csv(file_path)
    
    # Check if we have the required columns
    if (!all(c("mz", "time", "p.value", "F.stat") %in% names(df))) {
      cat("  Skipping: missing required columns\n")
      next
    }
    
    # Remove rows with missing mz or time
    df_clean <- df %>% filter(!is.na(mz) & !is.na(time) & !is.na(p.value) & !is.na(F.stat))
    
    if (nrow(df_clean) == 0) {
      cat("  Skipping: no valid data after removing NAs\n")
      next
    }
    
    cat("  Data:", nrow(df_clean), "valid features\n")
    
    # Prepare data for metapone
    data_matrix <- df_clean %>% 
      dplyr::select(mz, time, p.value, F.stat) %>% 
      as.matrix()
    
    # Rename columns to what metapone expects
    colnames(data_matrix) <- c("mz", "time", "p.value", "t.value")
    
    # Run metapone
    cat("  Running metapone in", mode, "mode...\n")
    
    dat_list <- list(data_matrix)
    type_list <- list(mode)
    
    metapone.fit <- metapone(dat_list, type_list, pa, hmdbCompMZ = hmdbCompMZ,
                             pos.adductlist = pos_adduct, 
                             neg.adductlist = neg_adduct,
                             p.threshold = p_thres, 
                             n.permu = n_permu,
                             fractional.count.power = 0.5, 
                             max.match.count = 10, 
                             use.fgsea = FALSE)
    
    # Save metapone results as RDS
    result_name <- paste0(base_name, "_metapone_", mode, ".rds")
    result_path <- paste0(metapone_dir, result_name)
    saveRDS(metapone.fit, result_path)
    cat("  Saved RDS:", result_name, "\n")
    
    # Try to extract and save results as CSV
    tryCatch({
      if (isS4(metapone.fit)) {
        # Extract test.result slot (main pathway enrichment results)
        if ("test.result" %in% slotNames(metapone.fit)) {
          test_result <- slot(metapone.fit, "test.result")
          
          if ((is.data.frame(test_result) || is.matrix(test_result)) && nrow(test_result) > 0) {
            csv_name <- paste0(base_name, "_metapone_", mode, ".csv")
            csv_path <- paste0(metapone_dir, csv_name)
            write.csv(as.data.frame(test_result), csv_path, row.names = FALSE)
            cat("  Saved pathway results CSV:", csv_name, "(", nrow(test_result), "pathways )\n")
          } else {
            cat("  Note: test.result slot is empty or not a table\n")
          }
        }
        
        # Also extract mapped.features if available (optional - shows which features mapped to pathways)
        if ("mapped.features" %in% slotNames(metapone.fit)) {
          mapped_features <- slot(metapone.fit, "mapped.features")
          
          if ((is.data.frame(mapped_features) || is.matrix(mapped_features)) && nrow(mapped_features) > 0) {
            mapped_csv_name <- paste0(base_name, "_metapone_", mode, "_mapped_features.csv")
            mapped_csv_path <- paste0(metapone_dir, mapped_csv_name)
            write.csv(as.data.frame(mapped_features), mapped_csv_path, row.names = FALSE)
            cat("  Saved mapped features CSV:", mapped_csv_name, "(", nrow(mapped_features), "features )\n")
          }
        }
      }
    }, error = function(e) {
      cat("  Note: Could not extract results:", e$message, "\n")
    })
    
  }, error = function(e) {
    cat("  ERROR processing file:", e$message, "\n")
  })
}

cat("\n\n========================================\n")
cat("Metapone analysis complete!\n")
cat("Results saved to:", metapone_dir, "\n")
cat("========================================\n")

###=====Step 9: Create summary of all metapone results====###
cat("\nCreating summary of metapone results...\n")
all_metapone_csv <- list.files(metapone_dir, pattern = "_metapone_.*\\.csv$", full.names = TRUE)

if (length(all_metapone_csv) > 0) {
  summary_list <- list()
  
  for (csv_file in all_metapone_csv) {
    file_name <- basename(csv_file)
    
    tryCatch({
      df <- read.csv(csv_file)
      
      if (nrow(df) > 0) {
        # Extract chemical and platform info from filename
        df$source_file <- file_name
        
        # Parse filename to extract exposure info
        # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_metapone_{mode}.csv
        parts <- strsplit(file_name, "_metapone_")[[1]]
        base_info <- parts[1]
        
        # Extract platforms
        platform_parts <- strsplit(base_info, "_vs_")[[1]]
        df$outcome_platform <- platform_parts[2]
        
        # Extract exposure platform and feature
        exp_parts <- strsplit(platform_parts[1], "_")[[1]]
        df$exposure_platform <- exp_parts[1]
        df$exposure_feature <- exp_parts[2]
        
        summary_list[[length(summary_list) + 1]] <- df
      }
    }, error = function(e) {
      cat("Error reading", file_name, ":", e$message, "\n")
    })
  }
  
  if (length(summary_list) > 0) {
    all_results <- dplyr::bind_rows(summary_list)
    summary_path <- paste0(metapone_dir, "ALL_metapone_results_summary.csv")
    write.csv(all_results, summary_path, row.names = FALSE)
    cat("Summary file created:", summary_path, "\n")
    cat("Total pathways across all analyses:", nrow(all_results), "\n")
  }
} else {
  cat("No CSV results found to summarize\n")
}

cat("\n========================================\n")
cat("COMPLETE PIPELINE FINISHED!\n")
cat("========================================\n")




#############==========using q values=============###########
###=====Step 8: Run metapone pathway enrichment analysis====###
cat("\n\n========================================\n")
cat("Running metapone pathway enrichment...\n")
cat("========================================\n")

# Load pathway annotations
pa <- readRDS("C:/Working/ADRD/Exogeous/5_development/4_WMAS/1_Input/pa_human.rds")
data("hmdbCompMZ")
pa <- pa %>% filter(flag == 1) # level-1 list

# Set parameters
pos_adduct <- c("M+2ACN+H", "M+ACN+H", "M+ACN+Na", "M+H", "M+K", "M+Na")
neg_adduct <- c("M-2H", "M-H2O-H", "M-H", "M+Na-2H", "M+Cl")
p_thres <- 0.05
n_permu <- 1000

# Get all merged files with mz/rt
merged_files <- list.files(pathway_dir, pattern = "_with_mz_rt\\.csv$", full.names = TRUE)

cat("Found", length(merged_files), "files to process\n")

# Create directory for metapone results
metapone_dir <- "C:/Working/ADRD/Exogeous/5_development/4_WMAS/3_Pathway_Enrichment/Metapone_Results/"
if (!dir.exists(metapone_dir)) {
  dir.create(metapone_dir, recursive = TRUE)
}

# Process each chemical file
for (file_path in merged_files) {
  file_name <- basename(file_path)
  cat("\n>>> Running metapone for:", file_name, "\n")
  
  # Extract info from filename
  base_name <- sub("_with_mz_rt\\.csv$", "", file_name)
  
  # Determine mode based on outcome platform
  # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_with_mz_rt.csv
  parts <- strsplit(base_name, "_vs_")[[1]]
  out_platform <- parts[2]
  
  # Set mode based on platform
  # C18 = negative mode, HILIC = positive mode
  if (out_platform == "c18") {
    mode <- "neg"
    cat("  Outcome platform: C18 -> Using NEGATIVE mode\n")
  } else if (out_platform == "hilic") {
    mode <- "pos"
    cat("  Outcome platform: HILIC -> Using POSITIVE mode\n")
  } else {
    cat("  Warning: Unknown platform:", out_platform, ". Skipping.\n")
    next
  }
  
  # Read the data
  tryCatch({
    df <- read.csv(file_path)
    
    # Check if we have the required columns
    if (!all(c("mz", "time", "p_adj_BH", "F.stat") %in% names(df))) {
      cat("  Skipping: missing required columns (need: mz, time, p_adj_BH, F.stat)\n")
      next
    }
    
    # Remove rows with missing mz, time, or p_adj_BH
    df_clean <- df %>% filter(!is.na(mz) & !is.na(time) & !is.na(p_adj_BH) & !is.na(F.stat))
    
    if (nrow(df_clean) == 0) {
      cat("  Skipping: no valid data after removing NAs\n")
      next
    }
    
    cat("  Data:", nrow(df_clean), "valid features\n")
    
    # Prepare data for metapone
    # Use p_adj_BH (FDR q-value) instead of raw p-value
    data_matrix <- df_clean %>% 
      dplyr::select(mz, time, p_adj_BH, F.stat) %>% 
      as.matrix()
    
    # Rename columns to what metapone expects
    # NOTE: metapone uses column name "p.value" but we're giving it FDR q-values
    colnames(data_matrix) <- c("mz", "time", "p.value", "t.value")
    
    # Run metapone with error handling
    cat("  Running metapone in", mode, "mode (using FDR q-values)...\n")
    
    # Close any open connections before running metapone
    closeAllConnections()
    
    dat_list <- list(data_matrix)
    type_list <- list(mode)
    
    metapone.fit <- metapone(dat_list, type_list, pa, hmdbCompMZ = hmdbCompMZ,
                             pos.adductlist = pos_adduct, 
                             neg.adductlist = neg_adduct,
                             p.threshold = p_thres, 
                             n.permu = n_permu,
                             fractional.count.power = 0.5, 
                             max.match.count = 10, 
                             use.fgsea = FALSE)
    
    # Close connections again after metapone
    closeAllConnections()
    
    # Save metapone results as RDS
    result_name <- paste0(base_name, "_metapone_", mode, ".rds")
    result_path <- paste0(metapone_dir, result_name)
    saveRDS(metapone.fit, result_path)
    cat("  Saved RDS:", result_name, "\n")
    
    # Try to extract and save results as CSV
    tryCatch({
      if (isS4(metapone.fit)) {
        # Extract test.result slot (main pathway enrichment results)
        if ("test.result" %in% slotNames(metapone.fit)) {
          test_result <- slot(metapone.fit, "test.result")
          
          if ((is.data.frame(test_result) || is.matrix(test_result)) && nrow(test_result) > 0) {
            csv_name <- paste0(base_name, "_metapone_", mode, ".csv")
            csv_path <- paste0(metapone_dir, csv_name)
            write.csv(as.data.frame(test_result), csv_path, row.names = FALSE)
            cat("  Saved pathway results CSV:", csv_name, "(", nrow(test_result), "pathways )\n")
          } else {
            cat("  Note: test.result slot is empty or not a table\n")
          }
        }
        
        # Also extract mapped.features if available (optional - shows which features mapped to pathways)
        if ("mapped.features" %in% slotNames(metapone.fit)) {
          mapped_features <- slot(metapone.fit, "mapped.features")
          
          if ((is.data.frame(mapped_features) || is.matrix(mapped_features)) && nrow(mapped_features) > 0) {
            mapped_csv_name <- paste0(base_name, "_metapone_", mode, "_mapped_features.csv")
            mapped_csv_path <- paste0(metapone_dir, mapped_csv_name)
            write.csv(as.data.frame(mapped_features), mapped_csv_path, row.names = FALSE)
            cat("  Saved mapped features CSV:", mapped_csv_name, "(", nrow(mapped_features), "features )\n")
          }
        }
      }
    }, error = function(e) {
      cat("  Note: Could not extract results:", e$message, "\n")
    })
    
  }, error = function(e) {
    cat("  ERROR processing file:", e$message, "\n")
  })
}

cat("\n\n========================================\n")
cat("Metapone analysis complete!\n")
cat("Results saved to:", metapone_dir, "\n")
cat("========================================\n")

###=====Step 9: Create summary of all metapone results====###
cat("\nCreating summary of metapone results...\n")
all_metapone_csv <- list.files(metapone_dir, pattern = "_metapone_.*\\.csv$", full.names = TRUE)

if (length(all_metapone_csv) > 0) {
  summary_list <- list()
  
  for (csv_file in all_metapone_csv) {
    file_name <- basename(csv_file)
    
    tryCatch({
      df <- read.csv(csv_file)
      
      if (nrow(df) > 0) {
        # Extract chemical and platform info from filename
        df$source_file <- file_name
        
        # Parse filename to extract exposure info
        # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_metapone_{mode}.csv
        parts <- strsplit(file_name, "_metapone_")[[1]]
        base_info <- parts[1]
        
        # Extract platforms
        platform_parts <- strsplit(base_info, "_vs_")[[1]]
        df$outcome_platform <- platform_parts[2]
        
        # Extract exposure platform and feature
        exp_parts <- strsplit(platform_parts[1], "_")[[1]]
        df$exposure_platform <- exp_parts[1]
        df$exposure_feature <- exp_parts[2]
        
        summary_list[[length(summary_list) + 1]] <- df
      }
    }, error = function(e) {
      cat("Error reading", file_name, ":", e$message, "\n")
    })
  }
  
  if (length(summary_list) > 0) {
    all_results <- dplyr::bind_rows(summary_list)
    summary_path <- paste0(metapone_dir, "ALL_metapone_results_summary.csv")
    write.csv(all_results, summary_path, row.names = FALSE)
    cat("Summary file created:", summary_path, "\n")
    cat("Total pathways across all analyses:", nrow(all_results), "\n")
  }
} else {
  cat("No CSV results found to summarize\n")
}

cat("\n========================================\n")
cat("COMPLETE PIPELINE FINISHED!\n")
cat("========================================\n")




library(tidyverse)

# Set directory where metapone RDS files are stored
metapone_dir <- "C:/Working/ADRD/Exogeous/5_development/4_WMAS/3_Pathway_Enrichment/Metapone_Results/"

# Get all RDS files
rds_files <- list.files(metapone_dir, pattern = "_metapone_.*\\.rds$", full.names = TRUE)

cat("Found", length(rds_files), "RDS files to re-extract\n")

# Process each RDS file
for (rds_file in rds_files) {
  file_name <- basename(rds_file)
  cat("\n>>> Processing:", file_name, "\n")
  
  tryCatch({
    # Load the metapone object
    metapone.fit <- readRDS(rds_file)
    
    # Extract base name (remove .rds extension)
    base_name <- sub("\\.rds$", "", file_name)
    
    # Extract test.result slot (main pathway enrichment results)
    if (isS4(metapone.fit) && "test.result" %in% slotNames(metapone.fit)) {
      test_result <- slot(metapone.fit, "test.result")
      
      if ((is.data.frame(test_result) || is.matrix(test_result)) && nrow(test_result) > 0) {
        # Convert to data frame and preserve row names as a column
        test_result_df <- as.data.frame(test_result)
        test_result_df$Pathway <- rownames(test_result_df)
        
        # Reorder columns to put Pathway first
        test_result_df <- test_result_df %>%
          dplyr::select(Pathway, everything())
        
        # Save with pathway names included
        csv_name <- paste0(base_name, "_with_pathway_names.csv")
        csv_path <- file.path(metapone_dir, csv_name)
        write.csv(test_result_df, csv_path, row.names = FALSE)
        cat("  Saved:", csv_name, "(", nrow(test_result_df), "pathways )\n")
      } else {
        cat("  Note: test.result slot is empty or not a table\n")
      }
    } else {
      cat("  Note: Could not find test.result slot\n")
    }
    
    # Also extract mapped.features if available
    if (isS4(metapone.fit) && "mapped.features" %in% slotNames(metapone.fit)) {
      mapped_features <- slot(metapone.fit, "mapped.features")
      
      if ((is.data.frame(mapped_features) || is.matrix(mapped_features)) && nrow(mapped_features) > 0) {
        # Convert to data frame and preserve row names
        mapped_features_df <- as.data.frame(mapped_features)
        if (!is.null(rownames(mapped_features_df)) && !all(rownames(mapped_features_df) == as.character(1:nrow(mapped_features_df)))) {
          mapped_features_df$Feature_or_Pathway <- rownames(mapped_features_df)
          mapped_features_df <- mapped_features_df %>%
            dplyr::select(Feature_or_Pathway, everything())
        }
        
        mapped_csv_name <- paste0(base_name, "_mapped_features_with_names.csv")
        mapped_csv_path <- file.path(metapone_dir, mapped_csv_name)
        write.csv(mapped_features_df, mapped_csv_path, row.names = FALSE)
        cat("  Saved:", mapped_csv_name, "(", nrow(mapped_features_df), "features )\n")
      }
    }
    
  }, error = function(e) {
    cat("  ERROR processing file:", e$message, "\n")
  })
}

cat("\n========================================\n")
cat("Re-extraction complete!\n")
cat("Results saved to:", metapone_dir, "\n")
cat("========================================\n")

# Create updated summary with pathway names
cat("\nCreating updated summary of metapone results...\n")
all_metapone_csv <- list.files(metapone_dir, pattern = "_with_pathway_names\\.csv$", full.names = TRUE)

if (length(all_metapone_csv) > 0) {
  summary_list <- list()
  
  for (csv_file in all_metapone_csv) {
    file_name <- basename(csv_file)
    
    tryCatch({
      df <- read.csv(csv_file)
      
      if (nrow(df) > 0) {
        # Extract chemical and platform info from filename
        df$source_file <- file_name
        
        # Parse filename to extract exposure info
        # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_metapone_{mode}_with_pathway_names.csv
        parts <- strsplit(file_name, "_metapone_")[[1]]
        base_info <- parts[1]
        
        # Extract platforms
        platform_parts <- strsplit(base_info, "_vs_")[[1]]
        df$outcome_platform <- platform_parts[2]
        
        # Extract exposure platform and feature
        exp_parts <- strsplit(platform_parts[1], "_")[[1]]
        df$exposure_platform <- exp_parts[1]
        df$exposure_feature <- exp_parts[2]
        
        # Extract the chemical name (everything between feature and _vs_)
        chemical_part <- sub("^[^_]+_[^_]+_", "", platform_parts[1])
        df$chemical <- chemical_part
        
        summary_list[[length(summary_list) + 1]] <- df
      }
    }, error = function(e) {
      cat("Error reading", file_name, ":", e$message, "\n")
    })
  }
  
  if (length(summary_list) > 0) {
    all_results <- dplyr::bind_rows(summary_list)
    summary_path <- file.path(metapone_dir, "ALL_metapone_results_with_pathway_names.csv")
    write.csv(all_results, summary_path, row.names = FALSE)
    cat("Summary file created:", summary_path, "\n")
    cat("Total pathways across all analyses:", nrow(all_results), "\n")
  }
} else {
  cat("No CSV results found to summarize\n")
}