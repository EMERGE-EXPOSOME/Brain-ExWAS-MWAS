## ===== APOE Stratification Analysis ===== ##
## ===== Ordinal logistic regression - APOE Stratified ===== ##

library(dplyr)
library(stringr)
library(MASS)
library(ggplot2)

## ---- Inputs ----
met_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Cleaned_data_for_MWAS_c18.csv"  # wide V1..Vn, 'Sample_ID'
demo_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Cleaned_data_demographics.csv" # has Sample_ID + covariates/outcomes
map_path  <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Chemical_Feature_Mapping_c18.csv"
out_rdata <- "C:/Working/ADRD/Exogeous/5_development/2_Output_dataset/4_Strat_APOE/APOE_c18_notimputed.RData"
out_csv   <- "C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE/APOE_c18_notimputed.csv"

## ===== Options =====
do_impute <- FALSE   # TRUE = min/2 imputation on features; FALSE = skip
missingness_threshold <- 100  # Remove features with >40% missing

## ===== Load =====
met  <- read.csv(met_path,  check.names = FALSE)
demo <- read.csv(demo_path, check.names = FALSE)
map  <- read.csv(map_path)

## ===== Harmonize IDs =====
clean_id <- function(x) toupper(trimws(as.character(x)))
met  <- met  %>% mutate(Sample_ID = clean_id(Sample_ID))
demo <- demo %>% mutate(Sample_ID = clean_id(Sample_ID))
demo <- demo %>% arrange(Sample_ID) %>% distinct(Sample_ID, .keep_all = TRUE)

## ===== Merge demo -> metabolites =====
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
exo_cols  <- intersect(feat_cols, names(merged))
message("Found ", length(exo_cols), " mapped feature columns.")

## ===== Remove features with >40% missing values =====
message("\n=== Filtering features by missingness ===")

# Calculate missingness for each feature
na_percent <- sapply(merged[exo_cols], function(x) sum(is.na(x)) / length(x) * 100)

# Identify features to keep (<=40% missing)
features_to_keep <- names(na_percent[na_percent <= missingness_threshold])

message("Total features before filtering: ", length(exo_cols))
message("Features with >", missingness_threshold, "% missing: ", sum(na_percent > missingness_threshold))
message("Features kept (<=", missingness_threshold, "% missing): ", length(features_to_keep))

# Update exo_cols to only include features with <=40% missing
exo_cols <- features_to_keep

# Show distribution of missingness
message("\nMissingness distribution:")
message("  0-10% missing: ", sum(na_percent <= 10))
message("  10-20% missing: ", sum(na_percent > 10 & na_percent <= 20))
message("  20-30% missing: ", sum(na_percent > 20 & na_percent <= 30))
message("  30-40% missing: ", sum(na_percent > 30 & na_percent <= 40))
message("  >40% missing: ", sum(na_percent > 40))

## ===== Optional imputation: min/2 on features =====
if (isTRUE(do_impute)) {
  message("\nImputing feature NAs with min/2 per column...")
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

## ===== Build analysis dataset =====
keep_first <- c("Sample_ID","ABC","Braak_Stage","CERAD","ADI_NATRANK",
                "Age_MY","race","sex","edu_cat","APOE_e4_count","PMI_MY")
keep_first <- keep_first[keep_first %in% names(merged)]

order_cols <- c(keep_first, exo_cols)
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)

## ===== Ordinal logistic models (APOE-stratified) =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists (numeric + factor)
covars_num <- c("Age_MY","ADI_NATRANK","PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","sex","edu_cat","APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

# Helper to run all feature ~ marker models on a given dataset
.run_olr_block <- function(df_in, covars_fac_in, stratum_label) {
  rows <- list(); k <- 0L
  for (mk in ad_markers) {
    for (feat in exo_cols) {
      
      vars <- unique(c(mk, feat, covars_num, covars_fac_in))
      
      # Step 1: Check for complete cases
      cc   <- complete.cases(df_in[, vars, drop=FALSE])
      dfm  <- droplevels(df_in[cc, vars, drop=FALSE])
      if (nrow(dfm) < 10) next
      
      # Step 2: Convert feature to numeric
      if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- suppressWarnings(as.numeric(dfm[[feat]]))
      
      # Step 3: Check for NA, infinite, or zero variance in the feature
      if (all(is.na(dfm[[feat]]))) next
      if (any(is.infinite(dfm[[feat]]))) next
      if (!is.finite(sd(dfm[[feat]], na.rm=TRUE))) next
      if (sd(dfm[[feat]], na.rm=TRUE) == 0) next
      
      # Step 4: Remove any remaining NAs in feature
      if (any(is.na(dfm[[feat]]))) {
        dfm <- dfm[!is.na(dfm[[feat]]), ]
        if (nrow(dfm) < 10) next
      }
      
      # Step 5: Check covariates for issues
      for (cov_num in covars_num) {
        if (cov_num %in% names(dfm)) {
          if (any(is.na(dfm[[cov_num]])) || any(is.infinite(dfm[[cov_num]]))) {
            dfm <- dfm[is.finite(dfm[[cov_num]]) & !is.na(dfm[[cov_num]]), ]
          }
        }
      }
      if (nrow(dfm) < 10) next
      
      # Step 6: Build formula
      rhs_terms <- c(feat, covars_num, covars_fac_in)
      fml <- as.formula(paste(mk, "~", paste(rhs_terms, collapse=" + ")))
      
      # Step 7: Fit model with error handling
      fit <- try(polr(fml, data=dfm, Hess=TRUE, na.action=na.omit), silent=TRUE)
      if (inherits(fit, "try-error")) next
      
      # Step 8: Extract coefficients
      beta <- suppressWarnings(fit$coefficients[feat])
      se   <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
      if (is.na(beta) || is.na(se)) next
      
      OR     <- exp(beta)
      CI_low <- exp(beta - 1.96*se)
      CI_high<- exp(beta + 1.96*se)
      z      <- beta/se
      p      <- 2*pnorm(-abs(z))
      
      k <- k + 1L
      rows[[k]] <- data.frame(
        APOE_stratum = stratum_label,
        marker  = mk,
        feature = feat,
        OR = OR, CI_low = CI_low, CI_high = CI_high,
        z = z, p.value = p,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) return(NULL)
  bind_rows(rows)
}

## ---- Remove APOE from covariates for stratified runs ----
covars_fac_apoe <- setdiff(covars_fac, "APOE_e4_count")

## ---- Run: APOE ε4 = 0 (no ε4 alleles) ----
has_apoe0 <- "APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) == "0")
res_apoe0 <- NULL
if (has_apoe0) {
  df_apoe0 <- subset(data2, as.character(APOE_e4_count) == "0")
  if (nrow(df_apoe0) >= 10) {
    message("\nRunning APOE ε4=0 analysis (n=", nrow(df_apoe0), ")...")
    res_apoe0 <- .run_olr_block(df_apoe0, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_0")
    if (!is.null(res_apoe0) && nrow(res_apoe0) > 0) {
      message("APOE ε4=0: ", nrow(res_apoe0), " models fit successfully")
    }
  } else {
    message("APOE ε4=0: insufficient samples (n=", nrow(df_apoe0), ")")
  }
} else {
  message("APOE ε4=0: no samples found")
}

## ---- Run: APOE ε4 = 1 or 2 (carriers) ----
has_apoe_pos <- "APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) %in% c("1","2"))
res_apoe_pos <- NULL
if (has_apoe_pos) {
  df_apoe_pos <- subset(data2, as.character(APOE_e4_count) %in% c("1","2"))
  if (nrow(df_apoe_pos) >= 10) {
    message("\nRunning APOE ε4=1/2 analysis (n=", nrow(df_apoe_pos), ")...")
    res_apoe_pos <- .run_olr_block(df_apoe_pos, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_pos")
    if (!is.null(res_apoe_pos) && nrow(res_apoe_pos) > 0) {
      message("APOE ε4=1/2: ", nrow(res_apoe_pos), " models fit successfully")
    }
  } else {
    message("APOE ε4=1/2: insufficient samples (n=", nrow(df_apoe_pos), ")")
  }
} else {
  message("APOE ε4=1/2: no samples found")
}

## ---- Combine & annotate ----
results_apoe <- bind_rows(res_apoe0, res_apoe_pos)

if (is.null(results_apoe) || !nrow(results_apoe)) {
  stop("No APOE-stratified models fit; check missingness and covariates.")
}

# Map IDs & names
results_apoe$Final_Feature_ID <- as.integer(sub("^V","", results_apoe$feature))
results_apoe <- merge(results_apoe,
                      unique(map[,c("Final_Feature_ID","CNAME")]),
                      by="Final_Feature_ID",
                      all.x=TRUE)

# BH within (marker, APOE_stratum)
results_apoe <- results_apoe %>%
  group_by(marker, APOE_stratum) %>%
  mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  arrange(APOE_stratum, marker, p_adj_BH, p.value)

# Peek
head(results_apoe, 20)

## ---- Save combined results ----
write.csv(results_apoe, out_csv, row.names = FALSE)
cat("APOE-stratified results written to:\n  ", out_csv, "\n")

## ===== Z-test for APOE Differences in Coefficients ===== ##

message("\n=== Conducting APOE difference tests ===")

# Use the results_apoe dataframe which already has CNAME
# Split by APOE_stratum
res_apoe0_with_cname <- results_apoe %>%
  filter(APOE_stratum == "APOE_e4_0")

res_apoe_pos_with_cname <- results_apoe %>%
  filter(APOE_stratum == "APOE_e4_pos")

# Check if we have both
if (nrow(res_apoe0_with_cname) > 0 && nrow(res_apoe_pos_with_cname) > 0) {
  
  # Combine for comparison
  apoe_comparison <- res_apoe0_with_cname %>%
    inner_join(
      res_apoe_pos_with_cname,
      by = c("marker", "feature", "Final_Feature_ID", "CNAME"),
      suffix = c("_apoe0", "_apoe_pos")
    )
  
  message("Features to compare: ", nrow(apoe_comparison))
  
  ## ---- Calculate Z-test for difference FOR EACH CHEMICAL ----
  apoe_comparison <- apoe_comparison %>%
    mutate(
      # Convert OR back to log scale (beta)
      beta_apoe0 = log(OR_apoe0),
      beta_apoe_pos = log(OR_apoe_pos),
      
      # Calculate SE from OR and CI
      se_apoe0 = (log(CI_high_apoe0) - log(CI_low_apoe0)) / (2 * 1.96),
      se_apoe_pos = (log(CI_high_apoe_pos) - log(CI_low_apoe_pos)) / (2 * 1.96),
      
      # Z-test for difference in betas
      z_diff = (beta_apoe_pos - beta_apoe0) / sqrt(se_apoe0^2 + se_apoe_pos^2),
      p_diff_chemical = 2 * pnorm(-abs(z_diff)),  # P-value for APOE difference
      
      # Effect size metrics
      OR_ratio = OR_apoe_pos / OR_apoe0,
      beta_diff = beta_apoe_pos - beta_apoe0,
      
      # Direction of effect
      stronger_in = case_when(
        p_diff_chemical >= 0.05 ~ "No difference",
        OR_apoe_pos > OR_apoe0 ~ "APOE_e4_carriers",
        OR_apoe0 > OR_apoe_pos ~ "APOE_e4_non_carriers",
        TRUE ~ "No difference"
      )
    )
  
  ## ---- Adjust p-values (FDR correction within each marker) ----
  apoe_comparison <- apoe_comparison %>%
    group_by(marker) %>%
    mutate(
      p_diff_chemical_adj_BH = p.adjust(p_diff_chemical, method = "BH")
    ) %>%
    ungroup() %>%
    arrange(marker, p_diff_chemical)
  
  ## ---- Save ALL results (no filtering) ----
  out_apoe_diff <- sub("\\.csv$", "_APOE_Difference.csv", out_csv)
  write.csv(apoe_comparison, out_apoe_diff, row.names = FALSE)
  
  message("\nAll APOE difference test results saved to:\n  ", out_apoe_diff)
  message("Total rows exported: ", nrow(apoe_comparison))
  
  ## ---- Summary statistics ----
  message("\n=== Summary of APOE Differences by Marker ===")
  summary_by_marker_apoe <- apoe_comparison %>%
    group_by(marker) %>%
    summarise(
      n_total_chemicals = n(),
      n_sig_diff_nominal = sum(p_diff_chemical < 0.05, na.rm=TRUE),
      n_sig_diff_adjusted = sum(p_diff_chemical_adj_BH < 0.05, na.rm=TRUE),
      n_stronger_carriers = sum(stronger_in == "APOE_e4_carriers", na.rm=TRUE),
      n_stronger_non_carriers = sum(stronger_in == "APOE_e4_non_carriers", na.rm=TRUE),
      pct_sig_nominal = round(100 * n_sig_diff_nominal / n_total_chemicals, 1),
      .groups = "drop"
    )
  
  print(summary_by_marker_apoe)
  
  message("\n=== Column names in output file ===")
  message(paste(names(apoe_comparison), collapse = ", "))
  
} else {
  message("\nWARNING: Cannot perform APOE difference test - missing one or both strata results")
}

## ===== Forest Plot for APOE-Stratified Results ===== ##

message("\n=== Creating forest plots for APOE stratification ===")

# Load chemical group mapping if not already loaded
map_combined <- map %>%
  dplyr::select(Final_Feature_ID, CNAME, chemical_group = Group) %>%
  distinct()

# Merge with chemical group info
results_plot <- results_apoe %>%
  left_join(map_combined %>% dplyr::select(Final_Feature_ID, chemical_group), 
            by = "Final_Feature_ID")

# Create group name mapping
group_names <- c(
  "1" = "Group1: Dietary amino acids & peptides",
  "2" = "Group2: Dietary lipids & nutrients",
  "3" = "Group3: Plant / phenolic / carbohydrate metabolites",
  "4" = "Group4: Environmental xenobiotics",
  "5" = "Group5: Drug / Dietary Stimulants"
)

# Apply group names
results_plot <- results_plot %>%
  mutate(
    group_number = as.character(chemical_group),
    chemical_group_label = ifelse(as.character(chemical_group) %in% names(group_names),
                                  group_names[as.character(chemical_group)],
                                  paste0("Group", chemical_group))
  )

## ---- Forest plot settings ----
outcome_to_plot <- "CERAD"  # Change to "ABC" or "Braak_Stage" as needed
show_significant_only <- FALSE  # TRUE = only p < 0.05
limit_per_group <- TRUE         # Limit features per group
top_n_per_group <- 10           # Top N features per group

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot)

# Optional: filter for significance
if (show_significant_only) {
  plot_data_filtered <- plot_data_filtered %>%
    filter(p.value < 0.05)
}

# Optional: limit to top N per group
if (limit_per_group) {
  plot_data_filtered <- plot_data_filtered %>%
    group_by(chemical_group_label, APOE_stratum) %>%
    arrange(p.value) %>%
    slice_head(n = top_n_per_group) %>%
    ungroup()
}

## ---- Create feature labels ----
plot_data_filtered <- plot_data_filtered %>%
  mutate(
    feature_label = ifelse(!is.na(CNAME) & CNAME != "" & CNAME != "NA", 
                           CNAME,
                           feature)
  )

## ---- Prepare data for plotting ----
plot_data_final <- plot_data_filtered %>%
  mutate(
    group_number = as.numeric(group_number),
    significant = ifelse(p.value < 0.05, "Yes", "No")
  ) %>%
  arrange(group_number, APOE_stratum, desc(p.value))

# Create ordering for features
feature_order <- plot_data_final %>%
  dplyr::select(feature_label, group_number, chemical_group_label) %>%
  distinct() %>%
  arrange(group_number, feature_label) %>%
  pull(feature_label)

plot_data_final <- plot_data_final %>%
  mutate(feature_label = factor(feature_label, levels = feature_order))

## ===== Create Forest Plot =====
output_dir <- dirname(out_csv)

if (nrow(plot_data_final) > 0) {
  
  p1 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    # Reference line at OR = 1
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.7) +
    
    # Confidence intervals
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.3,
                   linewidth = 0.6,
                   position = position_dodge(width = 0.6)) +
    
    # Point estimates
    geom_point(aes(shape = APOE_stratum),
               size = 3,
               position = position_dodge(width = 0.6)) +
    
    # Facet by chemical group
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    
    # Colors
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    # Shapes
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    # Labels
    labs(
      title = paste0("APOE-Stratified Analysis: ", outcome_to_plot),
      subtitle = paste0(ifelse(show_significant_only, "Significant features only (p < 0.05)", "All features"),
                        ifelse(limit_per_group, paste0(" | Top ", top_n_per_group, " per group"), "")),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    
    # Theme
    theme_bw(base_size = 12) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray30")
    )
  
  print(p1)
  
  # Save plot
  output_file <- file.path(output_dir, paste0("Forest_Plot_APOE_Stratified_", outcome_to_plot, ".png"))
  ggsave(output_file, plot = p1,
         width = 10,
         height = max(10, nrow(plot_data_filtered)/2 * 0.3),
         limitsize = FALSE)
  
  message("\n========== Forest plot saved to: ==========")
  message(output_file)
  
  ## ===== Create Compact Version =====
  p2 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.2,
                   linewidth = 0.5,
                   position = position_dodge(width = 0.5)) +
    geom_point(aes(shape = APOE_stratum),
               size = 2.5,
               position = position_dodge(width = 0.5)) +
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    labs(
      title = paste0("APOE-Stratified: ", outcome_to_plot),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 9, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      axis.text.y = element_text(size = 8),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing.y = unit(0.1, "lines"),
      plot.title = element_text(face = "bold", size = 12)
    )
  
  print(p2)
  
  # Save compact plot
  output_compact <- file.path(output_dir, paste0("Forest_Plot_APOE_Stratified_", outcome_to_plot, "_compact.jpg"))
  ggsave(output_compact, plot = p2,
         width = 7,
         height = max(8, nrow(plot_data_filtered)/2 * 0.25),
         dpi = 300,
         limitsize = FALSE)
  
  message("\n========== Compact forest plot saved to: ==========")
  message(output_compact)
  
} else {
  message("\nWARNING: No data available for forest plot after filtering")
}

message("\n========== APOE-stratified analysis complete! ==========")


##hilic##
## ---- Inputs ----
met_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Cleaned_data_for_MWAS_hilic.csv"  # wide V1..Vn, 'Sample_ID'
demo_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Cleaned_data_demographics.csv" # has Sample_ID + covariates/outcomes
map_path  <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Chemical_Feature_Mapping_hilic.csv"
out_rdata <- "C:/Working/ADRD/Exogeous/5_development/2_Output_dataset/4_Strat_APOE/APOE_hilic_notimputed.RData"
out_csv   <- "C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE/APOE_hilic_notimputed.csv"

## ===== Options =====
do_impute <- FALSE   # TRUE = min/2 imputation on features; FALSE = skip
missingness_threshold <- 40  # Remove features with >40% missing

## ===== Load =====
met  <- read.csv(met_path,  check.names = FALSE)
demo <- read.csv(demo_path, check.names = FALSE)
map  <- read.csv(map_path)

## ===== Harmonize IDs =====
clean_id <- function(x) toupper(trimws(as.character(x)))
met  <- met  %>% mutate(Sample_ID = clean_id(Sample_ID))
demo <- demo %>% mutate(Sample_ID = clean_id(Sample_ID))
demo <- demo %>% arrange(Sample_ID) %>% distinct(Sample_ID, .keep_all = TRUE)

## ===== Merge demo -> metabolites =====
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
exo_cols  <- intersect(feat_cols, names(merged))
message("Found ", length(exo_cols), " mapped feature columns.")

## ===== Remove features with >40% missing values =====
message("\n=== Filtering features by missingness ===")

# Calculate missingness for each feature
na_percent <- sapply(merged[exo_cols], function(x) sum(is.na(x)) / length(x) * 100)

# Identify features to keep (<=40% missing)
features_to_keep <- names(na_percent[na_percent <= missingness_threshold])

message("Total features before filtering: ", length(exo_cols))
message("Features with >", missingness_threshold, "% missing: ", sum(na_percent > missingness_threshold))
message("Features kept (<=", missingness_threshold, "% missing): ", length(features_to_keep))

# Update exo_cols to only include features with <=40% missing
exo_cols <- features_to_keep

# Show distribution of missingness
message("\nMissingness distribution:")
message("  0-10% missing: ", sum(na_percent <= 10))
message("  10-20% missing: ", sum(na_percent > 10 & na_percent <= 20))
message("  20-30% missing: ", sum(na_percent > 20 & na_percent <= 30))
message("  30-40% missing: ", sum(na_percent > 30 & na_percent <= 40))
message("  >40% missing: ", sum(na_percent > 40))

## ===== Optional imputation: min/2 on features =====
if (isTRUE(do_impute)) {
  message("\nImputing feature NAs with min/2 per column...")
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

## ===== Build analysis dataset =====
keep_first <- c("Sample_ID","ABC","Braak_Stage","CERAD","ADI_NATRANK",
                "Age_MY","race","sex","edu_cat","APOE_e4_count","PMI_MY")
keep_first <- keep_first[keep_first %in% names(merged)]

order_cols <- c(keep_first, exo_cols)
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)

## ===== Ordinal logistic models (APOE-stratified) =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists (numeric + factor)
covars_num <- c("Age_MY","ADI_NATRANK","PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","sex","edu_cat","APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

# Helper to run all feature ~ marker models on a given dataset
.run_olr_block <- function(df_in, covars_fac_in, stratum_label) {
  rows <- list(); k <- 0L
  for (mk in ad_markers) {
    for (feat in exo_cols) {
      
      vars <- unique(c(mk, feat, covars_num, covars_fac_in))
      
      # Step 1: Check for complete cases
      cc   <- complete.cases(df_in[, vars, drop=FALSE])
      dfm  <- droplevels(df_in[cc, vars, drop=FALSE])
      if (nrow(dfm) < 10) next
      
      # Step 2: Convert feature to numeric
      if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- suppressWarnings(as.numeric(dfm[[feat]]))
      
      # Step 3: Check for NA, infinite, or zero variance in the feature
      if (all(is.na(dfm[[feat]]))) next
      if (any(is.infinite(dfm[[feat]]))) next
      if (!is.finite(sd(dfm[[feat]], na.rm=TRUE))) next
      if (sd(dfm[[feat]], na.rm=TRUE) == 0) next
      
      # Step 4: Remove any remaining NAs in feature
      if (any(is.na(dfm[[feat]]))) {
        dfm <- dfm[!is.na(dfm[[feat]]), ]
        if (nrow(dfm) < 10) next
      }
      
      # Step 5: Check covariates for issues
      for (cov_num in covars_num) {
        if (cov_num %in% names(dfm)) {
          if (any(is.na(dfm[[cov_num]])) || any(is.infinite(dfm[[cov_num]]))) {
            dfm <- dfm[is.finite(dfm[[cov_num]]) & !is.na(dfm[[cov_num]]), ]
          }
        }
      }
      if (nrow(dfm) < 10) next
      
      # Step 6: Build formula
      rhs_terms <- c(feat, covars_num, covars_fac_in)
      fml <- as.formula(paste(mk, "~", paste(rhs_terms, collapse=" + ")))
      
      # Step 7: Fit model with error handling
      fit <- try(polr(fml, data=dfm, Hess=TRUE, na.action=na.omit), silent=TRUE)
      if (inherits(fit, "try-error")) next
      
      # Step 8: Extract coefficients
      beta <- suppressWarnings(fit$coefficients[feat])
      se   <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
      if (is.na(beta) || is.na(se)) next
      
      OR     <- exp(beta)
      CI_low <- exp(beta - 1.96*se)
      CI_high<- exp(beta + 1.96*se)
      z      <- beta/se
      p      <- 2*pnorm(-abs(z))
      
      k <- k + 1L
      rows[[k]] <- data.frame(
        APOE_stratum = stratum_label,
        marker  = mk,
        feature = feat,
        OR = OR, CI_low = CI_low, CI_high = CI_high,
        z = z, p.value = p,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) return(NULL)
  bind_rows(rows)
}

## ---- Remove APOE from covariates for stratified runs ----
covars_fac_apoe <- setdiff(covars_fac, "APOE_e4_count")

## ---- Run: APOE ε4 = 0 (no ε4 alleles) ----
has_apoe0 <- "APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) == "0")
res_apoe0 <- NULL
if (has_apoe0) {
  df_apoe0 <- subset(data2, as.character(APOE_e4_count) == "0")
  if (nrow(df_apoe0) >= 10) {
    message("\nRunning APOE ε4=0 analysis (n=", nrow(df_apoe0), ")...")
    res_apoe0 <- .run_olr_block(df_apoe0, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_0")
    if (!is.null(res_apoe0) && nrow(res_apoe0) > 0) {
      message("APOE ε4=0: ", nrow(res_apoe0), " models fit successfully")
    }
  } else {
    message("APOE ε4=0: insufficient samples (n=", nrow(df_apoe0), ")")
  }
} else {
  message("APOE ε4=0: no samples found")
}

## ---- Run: APOE ε4 = 1 or 2 (carriers) ----
has_apoe_pos <- "APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) %in% c("1","2"))
res_apoe_pos <- NULL
if (has_apoe_pos) {
  df_apoe_pos <- subset(data2, as.character(APOE_e4_count) %in% c("1","2"))
  if (nrow(df_apoe_pos) >= 10) {
    message("\nRunning APOE ε4=1/2 analysis (n=", nrow(df_apoe_pos), ")...")
    res_apoe_pos <- .run_olr_block(df_apoe_pos, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_pos")
    if (!is.null(res_apoe_pos) && nrow(res_apoe_pos) > 0) {
      message("APOE ε4=1/2: ", nrow(res_apoe_pos), " models fit successfully")
    }
  } else {
    message("APOE ε4=1/2: insufficient samples (n=", nrow(df_apoe_pos), ")")
  }
} else {
  message("APOE ε4=1/2: no samples found")
}

## ---- Combine & annotate ----
results_apoe <- bind_rows(res_apoe0, res_apoe_pos)

if (is.null(results_apoe) || !nrow(results_apoe)) {
  stop("No APOE-stratified models fit; check missingness and covariates.")
}

# Map IDs & names
results_apoe$Final_Feature_ID <- as.integer(sub("^V","", results_apoe$feature))
results_apoe <- merge(results_apoe,
                      unique(map[,c("Final_Feature_ID","CNAME")]),
                      by="Final_Feature_ID",
                      all.x=TRUE)

# BH within (marker, APOE_stratum)
results_apoe <- results_apoe %>%
  group_by(marker, APOE_stratum) %>%
  mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  arrange(APOE_stratum, marker, p_adj_BH, p.value)

# Peek
head(results_apoe, 20)

## ---- Save combined results ----
write.csv(results_apoe, out_csv, row.names = FALSE)
cat("APOE-stratified results written to:\n  ", out_csv, "\n")

## ===== Z-test for APOE Differences in Coefficients ===== ##

message("\n=== Conducting APOE difference tests ===")

# Use the results_apoe dataframe which already has CNAME
# Split by APOE_stratum
res_apoe0_with_cname <- results_apoe %>%
  filter(APOE_stratum == "APOE_e4_0")

res_apoe_pos_with_cname <- results_apoe %>%
  filter(APOE_stratum == "APOE_e4_pos")

# Check if we have both
if (nrow(res_apoe0_with_cname) > 0 && nrow(res_apoe_pos_with_cname) > 0) {
  
  # Combine for comparison
  apoe_comparison <- res_apoe0_with_cname %>%
    inner_join(
      res_apoe_pos_with_cname,
      by = c("marker", "feature", "Final_Feature_ID", "CNAME"),
      suffix = c("_apoe0", "_apoe_pos")
    )
  
  message("Features to compare: ", nrow(apoe_comparison))
  
  ## ---- Calculate Z-test for difference FOR EACH CHEMICAL ----
  apoe_comparison <- apoe_comparison %>%
    mutate(
      # Convert OR back to log scale (beta)
      beta_apoe0 = log(OR_apoe0),
      beta_apoe_pos = log(OR_apoe_pos),
      
      # Calculate SE from OR and CI
      se_apoe0 = (log(CI_high_apoe0) - log(CI_low_apoe0)) / (2 * 1.96),
      se_apoe_pos = (log(CI_high_apoe_pos) - log(CI_low_apoe_pos)) / (2 * 1.96),
      
      # Z-test for difference in betas
      z_diff = (beta_apoe_pos - beta_apoe0) / sqrt(se_apoe0^2 + se_apoe_pos^2),
      p_diff_chemical = 2 * pnorm(-abs(z_diff)),  # P-value for APOE difference
      
      # Effect size metrics
      OR_ratio = OR_apoe_pos / OR_apoe0,
      beta_diff = beta_apoe_pos - beta_apoe0,
      
      # Direction of effect
      stronger_in = case_when(
        p_diff_chemical >= 0.05 ~ "No difference",
        OR_apoe_pos > OR_apoe0 ~ "APOE_e4_carriers",
        OR_apoe0 > OR_apoe_pos ~ "APOE_e4_non_carriers",
        TRUE ~ "No difference"
      )
    )
  
  ## ---- Adjust p-values (FDR correction within each marker) ----
  apoe_comparison <- apoe_comparison %>%
    group_by(marker) %>%
    mutate(
      p_diff_chemical_adj_BH = p.adjust(p_diff_chemical, method = "BH")
    ) %>%
    ungroup() %>%
    arrange(marker, p_diff_chemical)
  
  ## ---- Save ALL results (no filtering) ----
  out_apoe_diff <- sub("\\.csv$", "_APOE_Difference.csv", out_csv)
  write.csv(apoe_comparison, out_apoe_diff, row.names = FALSE)
  
  message("\nAll APOE difference test results saved to:\n  ", out_apoe_diff)
  message("Total rows exported: ", nrow(apoe_comparison))
  
  ## ---- Summary statistics ----
  message("\n=== Summary of APOE Differences by Marker ===")
  summary_by_marker_apoe <- apoe_comparison %>%
    group_by(marker) %>%
    summarise(
      n_total_chemicals = n(),
      n_sig_diff_nominal = sum(p_diff_chemical < 0.05, na.rm=TRUE),
      n_sig_diff_adjusted = sum(p_diff_chemical_adj_BH < 0.05, na.rm=TRUE),
      n_stronger_carriers = sum(stronger_in == "APOE_e4_carriers", na.rm=TRUE),
      n_stronger_non_carriers = sum(stronger_in == "APOE_e4_non_carriers", na.rm=TRUE),
      pct_sig_nominal = round(100 * n_sig_diff_nominal / n_total_chemicals, 1),
      .groups = "drop"
    )
  
  print(summary_by_marker_apoe)
  
  message("\n=== Column names in output file ===")
  message(paste(names(apoe_comparison), collapse = ", "))
  
} else {
  message("\nWARNING: Cannot perform APOE difference test - missing one or both strata results")
}

## ===== Forest Plot for APOE-Stratified Results ===== ##

message("\n=== Creating forest plots for APOE stratification ===")

# Load chemical group mapping if not already loaded
map_combined <- map %>%
  dplyr::select(Final_Feature_ID, CNAME, chemical_group = Group) %>%
  distinct()

# Merge with chemical group info
results_plot <- results_apoe %>%
  left_join(map_combined %>% dplyr::select(Final_Feature_ID, chemical_group), 
            by = "Final_Feature_ID")

# Create group name mapping
group_names <- c(
  "1" = "Group1: Dietary amino acids & peptides",
  "2" = "Group2: Dietary lipids & nutrients",
  "3" = "Group3: Plant / phenolic / carbohydrate metabolites",
  "4" = "Group4: Environmental xenobiotics",
  "5" = "Group5: Drug / Dietary Stimulants"
)

# Apply group names
results_plot <- results_plot %>%
  mutate(
    group_number = as.character(chemical_group),
    chemical_group_label = ifelse(as.character(chemical_group) %in% names(group_names),
                                  group_names[as.character(chemical_group)],
                                  paste0("Group", chemical_group))
  )

## ---- Forest plot settings ----
outcome_to_plot <- "CERAD"  # Change to "ABC" or "Braak_Stage" as needed
show_significant_only <- FALSE  # TRUE = only p < 0.05
limit_per_group <- TRUE         # Limit features per group
top_n_per_group <- 10           # Top N features per group

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot)

# Optional: filter for significance
if (show_significant_only) {
  plot_data_filtered <- plot_data_filtered %>%
    filter(p.value < 0.05)
}

# Optional: limit to top N per group
if (limit_per_group) {
  plot_data_filtered <- plot_data_filtered %>%
    group_by(chemical_group_label, APOE_stratum) %>%
    arrange(p.value) %>%
    slice_head(n = top_n_per_group) %>%
    ungroup()
}

## ---- Create feature labels ----
plot_data_filtered <- plot_data_filtered %>%
  mutate(
    feature_label = ifelse(!is.na(CNAME) & CNAME != "" & CNAME != "NA", 
                           CNAME,
                           feature)
  )

## ---- Prepare data for plotting ----
plot_data_final <- plot_data_filtered %>%
  mutate(
    group_number = as.numeric(group_number),
    significant = ifelse(p.value < 0.05, "Yes", "No")
  ) %>%
  arrange(group_number, APOE_stratum, desc(p.value))

# Create ordering for features
feature_order <- plot_data_final %>%
  dplyr::select(feature_label, group_number, chemical_group_label) %>%
  distinct() %>%
  arrange(group_number, feature_label) %>%
  pull(feature_label)

plot_data_final <- plot_data_final %>%
  mutate(feature_label = factor(feature_label, levels = feature_order))

## ===== Create Forest Plot =====
output_dir <- dirname(out_csv)

if (nrow(plot_data_final) > 0) {
  
  p1 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    # Reference line at OR = 1
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.7) +
    
    # Confidence intervals
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.3,
                   linewidth = 0.6,
                   position = position_dodge(width = 0.6)) +
    
    # Point estimates
    geom_point(aes(shape = APOE_stratum),
               size = 3,
               position = position_dodge(width = 0.6)) +
    
    # Facet by chemical group
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    
    # Colors
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    # Shapes
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    # Labels
    labs(
      title = paste0("APOE-Stratified Analysis: ", outcome_to_plot),
      subtitle = paste0(ifelse(show_significant_only, "Significant features only (p < 0.05)", "All features"),
                        ifelse(limit_per_group, paste0(" | Top ", top_n_per_group, " per group"), "")),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    
    # Theme
    theme_bw(base_size = 12) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray30")
    )
  
  print(p1)
  
  # Save plot
  output_file <- file.path(output_dir, paste0("Forest_Plot_APOE_Stratified_", outcome_to_plot, ".png"))
  ggsave(output_file, plot = p1,
         width = 10,
         height = max(10, nrow(plot_data_filtered)/2 * 0.3),
         limitsize = FALSE)
  
  message("\n========== Forest plot saved to: ==========")
  message(output_file)
  
  ## ===== Create Compact Version =====
  p2 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.2,
                   linewidth = 0.5,
                   position = position_dodge(width = 0.5)) +
    geom_point(aes(shape = APOE_stratum),
               size = 2.5,
               position = position_dodge(width = 0.5)) +
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    labs(
      title = paste0("APOE-Stratified: ", outcome_to_plot),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 9, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      axis.text.y = element_text(size = 8),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing.y = unit(0.1, "lines"),
      plot.title = element_text(face = "bold", size = 12)
    )
  
  print(p2)
  
  # Save compact plot
  output_compact <- file.path(output_dir, paste0("Forest_Plot_APOE_Stratified_", outcome_to_plot, "_compact.jpg"))
  ggsave(output_compact, plot = p2,
         width = 7,
         height = max(8, nrow(plot_data_filtered)/2 * 0.25),
         dpi = 300,
         limitsize = FALSE)
  
  message("\n========== Compact forest plot saved to: ==========")
  message(output_compact)
  
} else {
  message("\nWARNING: No data available for forest plot after filtering")
}

message("\n========== APOE-stratified analysis complete! ==========")



## ===== APOE Stratification Analysis - Combined c18 + hilic ===== ##
## ===== Ordinal logistic regression - APOE Stratified ===== ##

library(dplyr)
library(stringr)
library(MASS)
library(ggplot2)

## ===== Function to run APOE analysis for one platform ===== ##
run_apoe_analysis <- function(met_path, map_path, platform_name) {
  
  message("\n========== Processing ", platform_name, " ==========")
  
  demo_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/4_Strat_APOE/Cleaned_data_demographics.csv"
  
  ## ===== Options =====
  do_impute <- FALSE
  missingness_threshold <- 40
  
  ## ===== Load =====
  met  <- read.csv(met_path,  check.names = FALSE)
  demo <- read.csv(demo_path, check.names = FALSE)
  map  <- read.csv(map_path)
  
  ## ===== Harmonize IDs =====
  clean_id <- function(x) toupper(trimws(as.character(x)))
  met  <- met  %>% mutate(Sample_ID = clean_id(Sample_ID))
  demo <- demo %>% mutate(Sample_ID = clean_id(Sample_ID))
  demo <- demo %>% arrange(Sample_ID) %>% distinct(Sample_ID, .keep_all = TRUE)
  
  ## ===== Merge demo -> metabolites =====
  merged <- met %>% left_join(demo, by = "Sample_ID")
  
  ## ===== Outcomes =====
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
  
  # Braak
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
  # Race
  if ("race" %in% names(merged)) {
    r <- trimws(as.character(merged$race))
    r[!(r %in% c("White","Black"))] <- NA
    merged$race <- factor(r, levels = c("White","Black"))
  }
  
  # Sex
  if ("sex" %in% names(merged)) merged$sex <- factor(merged$sex)
  
  # APOE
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
  
  ## ===== Feature selection =====
  feat_ids <- unique(na.omit(suppressWarnings(as.integer(map$Final_Feature_ID))))
  feat_cols <- paste0("V", feat_ids)
  exo_cols  <- intersect(feat_cols, names(merged))
  message("Found ", length(exo_cols), " mapped feature columns.")
  
  ## ===== Remove features with >40% missing =====
  message("Filtering features by missingness...")
  na_percent <- sapply(merged[exo_cols], function(x) sum(is.na(x)) / length(x) * 100)
  features_to_keep <- names(na_percent[na_percent <= missingness_threshold])
  message("Features kept: ", length(features_to_keep), " / ", length(exo_cols))
  exo_cols <- features_to_keep
  
  ## ===== Optional imputation =====
  if (isTRUE(do_impute)) {
    message("Imputing feature NAs with min/2...")
    merged[exo_cols] <- lapply(merged[exo_cols], function(x) {
      if (all(is.na(x))) return(x)
      m <- min(x, na.rm = TRUE)
      x[is.na(x)] <- m / 2
      x
    })
  }
  
  ## ===== Keep only Sample_IDs starting with 'E' =====
  merged <- merged %>% filter(grepl("^E", Sample_ID))
  
  ## ===== Build analysis dataset =====
  keep_first <- c("Sample_ID","ABC","Braak_Stage","CERAD","ADI_NATRANK",
                  "Age_MY","race","sex","edu_cat","APOE_e4_count","PMI_MY")
  keep_first <- keep_first[keep_first %in% names(merged)]
  order_cols <- c(keep_first, exo_cols)
  data2 <- merged[, order_cols]
  
  ## ===== Run models =====
  ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
  
  covars_num <- c("Age_MY","ADI_NATRANK","PMI_MY")
  covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
  for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))
  
  covars_fac <- c("race","sex","edu_cat","APOE_e4_count")
  covars_fac <- covars_fac[covars_fac %in% names(data2)]
  covars_fac_apoe <- setdiff(covars_fac, "APOE_e4_count")
  
  # Helper function
  .run_olr_block <- function(df_in, covars_fac_in, stratum_label) {
    rows <- list(); k <- 0L
    for (mk in ad_markers) {
      for (feat in exo_cols) {
        vars <- unique(c(mk, feat, covars_num, covars_fac_in))
        cc   <- complete.cases(df_in[, vars, drop=FALSE])
        dfm  <- droplevels(df_in[cc, vars, drop=FALSE])
        if (nrow(dfm) < 10) next
        
        if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- suppressWarnings(as.numeric(dfm[[feat]]))
        if (all(is.na(dfm[[feat]]))) next
        if (any(is.infinite(dfm[[feat]]))) next
        if (!is.finite(sd(dfm[[feat]], na.rm=TRUE))) next
        if (sd(dfm[[feat]], na.rm=TRUE) == 0) next
        
        if (any(is.na(dfm[[feat]]))) {
          dfm <- dfm[!is.na(dfm[[feat]]), ]
          if (nrow(dfm) < 10) next
        }
        
        for (cov_num in covars_num) {
          if (cov_num %in% names(dfm)) {
            if (any(is.na(dfm[[cov_num]])) || any(is.infinite(dfm[[cov_num]]))) {
              dfm <- dfm[is.finite(dfm[[cov_num]]) & !is.na(dfm[[cov_num]]), ]
            }
          }
        }
        if (nrow(dfm) < 10) next
        
        rhs_terms <- c(feat, covars_num, covars_fac_in)
        fml <- as.formula(paste(mk, "~", paste(rhs_terms, collapse=" + ")))
        
        fit <- try(polr(fml, data=dfm, Hess=TRUE, na.action=na.omit), silent=TRUE)
        if (inherits(fit, "try-error")) next
        
        beta <- suppressWarnings(fit$coefficients[feat])
        se   <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
        if (is.na(beta) || is.na(se)) next
        
        OR     <- exp(beta)
        CI_low <- exp(beta - 1.96*se)
        CI_high<- exp(beta + 1.96*se)
        z      <- beta/se
        p      <- 2*pnorm(-abs(z))
        
        k <- k + 1L
        rows[[k]] <- data.frame(
          APOE_stratum = stratum_label,
          marker  = mk,
          feature = feat,
          OR = OR, CI_low = CI_low, CI_high = CI_high,
          z = z, p.value = p,
          stringsAsFactors = FALSE
        )
      }
    }
    if (!length(rows)) return(NULL)
    bind_rows(rows)
  }
  
  ## ---- Run APOE strata ----
  res_apoe0 <- NULL
  if ("APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) == "0")) {
    df_apoe0 <- subset(data2, as.character(APOE_e4_count) == "0")
    if (nrow(df_apoe0) >= 10) {
      message("Running APOE ε4=0 (n=", nrow(df_apoe0), ")...")
      res_apoe0 <- .run_olr_block(df_apoe0, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_0")
    }
  }
  
  res_apoe_pos <- NULL
  if ("APOE_e4_count" %in% names(data2) && any(na.omit(as.character(data2$APOE_e4_count)) %in% c("1","2"))) {
    df_apoe_pos <- subset(data2, as.character(APOE_e4_count) %in% c("1","2"))
    if (nrow(df_apoe_pos) >= 10) {
      message("Running APOE ε4=1/2 (n=", nrow(df_apoe_pos), ")...")
      res_apoe_pos <- .run_olr_block(df_apoe_pos, covars_fac_in = covars_fac_apoe, stratum_label = "APOE_e4_pos")
    }
  }
  
  ## ---- Combine & annotate ----
  results_apoe <- bind_rows(res_apoe0, res_apoe_pos)
  
  if (is.null(results_apoe) || !nrow(results_apoe)) {
    message("WARNING: No models fit for ", platform_name)
    return(NULL)
  }
  
  # Add platform identifier
  results_apoe$platform <- platform_name
  
  # Map IDs & names
  results_apoe$Final_Feature_ID <- as.integer(sub("^V","", results_apoe$feature))
  results_apoe <- merge(results_apoe,
                        unique(map[,c("Final_Feature_ID","CNAME","Group")]),
                        by="Final_Feature_ID",
                        all.x=TRUE)
  
  # BH within (marker, APOE_stratum)
  results_apoe <- results_apoe %>%
    group_by(marker, APOE_stratum) %>%
    mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
    ungroup() %>%
    arrange(APOE_stratum, marker, p_adj_BH, p.value)
  
  message("Completed ", platform_name, ": ", nrow(results_apoe), " results")
  
  return(results_apoe)
}

## ===== Run analysis for both platforms ===== ##

# c18
results_c18 <- run_apoe_analysis(
  met_path = "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_for_MWAS_c18.csv",
  map_path = "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_c18.csv",
  platform_name = "c18"
)

# hilic
results_hilic <- run_apoe_analysis(
  met_path = "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_for_MWAS_hilic.csv",
  map_path = "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_hilic.csv",
  platform_name = "hilic"
)

## ===== Combine both platforms ===== ##
message("\n========== Combining c18 and hilic results ==========")

results_combined <- bind_rows(results_c18, results_hilic)

if (is.null(results_combined) || nrow(results_combined) == 0) {
  stop("No results from either platform!")
}

message("Total combined results: ", nrow(results_combined))
message("  c18: ", sum(results_combined$platform == "c18"))
message("  hilic: ", sum(results_combined$platform == "hilic"))

## ===== Save combined results ===== ##
out_dir <- "C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_csv_combined <- file.path(out_dir, "APOE_c18_hilic_combined.csv")
write.csv(results_combined, out_csv_combined, row.names = FALSE)
message("\nCombined results saved to:\n  ", out_csv_combined)

## ===== Z-test for APOE Differences ===== ##

message("\n=== Conducting APOE difference tests (combined) ===")

res_apoe0_combined <- results_combined %>% filter(APOE_stratum == "APOE_e4_0")
res_apoe_pos_combined <- results_combined %>% filter(APOE_stratum == "APOE_e4_pos")

if (nrow(res_apoe0_combined) > 0 && nrow(res_apoe_pos_combined) > 0) {
  
  apoe_comparison <- res_apoe0_combined %>%
    inner_join(
      res_apoe_pos_combined,
      by = c("marker", "feature", "Final_Feature_ID", "CNAME", "platform"),
      suffix = c("_apoe0", "_apoe_pos")
    )
  
  message("Features to compare: ", nrow(apoe_comparison))
  
  apoe_comparison <- apoe_comparison %>%
    mutate(
      beta_apoe0 = log(OR_apoe0),
      beta_apoe_pos = log(OR_apoe_pos),
      se_apoe0 = (log(CI_high_apoe0) - log(CI_low_apoe0)) / (2 * 1.96),
      se_apoe_pos = (log(CI_high_apoe_pos) - log(CI_low_apoe_pos)) / (2 * 1.96),
      z_diff = (beta_apoe_pos - beta_apoe0) / sqrt(se_apoe0^2 + se_apoe_pos^2),
      p_diff_chemical = 2 * pnorm(-abs(z_diff)),
      OR_ratio = OR_apoe_pos / OR_apoe0,
      beta_diff = beta_apoe_pos - beta_apoe0,
      stronger_in = case_when(
        p_diff_chemical >= 0.05 ~ "No difference",
        OR_apoe_pos > OR_apoe0 ~ "APOE_e4_carriers",
        OR_apoe0 > OR_apoe_pos ~ "APOE_e4_non_carriers",
        TRUE ~ "No difference"
      )
    )
  
  apoe_comparison <- apoe_comparison %>%
    group_by(marker, platform) %>%
    mutate(p_diff_chemical_adj_BH = p.adjust(p_diff_chemical, method = "BH")) %>%
    ungroup() %>%
    arrange(marker, platform, p_diff_chemical)
  
  out_apoe_diff <- file.path(out_dir, "APOE_c18_hilic_combined_Difference.csv")
  write.csv(apoe_comparison, out_apoe_diff, row.names = FALSE)
  message("\nAPOE difference results saved to:\n  ", out_apoe_diff)
  
  summary_by_marker <- apoe_comparison %>%
    group_by(marker, platform) %>%
    summarise(
      n_total = n(),
      n_sig = sum(p_diff_chemical < 0.05, na.rm=TRUE),
      n_sig_adj = sum(p_diff_chemical_adj_BH < 0.05, na.rm=TRUE),
      n_stronger_carriers = sum(stronger_in == "APOE_e4_carriers", na.rm=TRUE),
      n_stronger_non_carriers = sum(stronger_in == "APOE_e4_non_carriers", na.rm=TRUE),
      .groups = "drop"
    )
  
  message("\n=== Summary by Marker and Platform ===")
  print(summary_by_marker)
}

## ===== Forest Plot for Combined Results ===== ##

message("\n=== Creating forest plots for combined APOE stratification ===")

# Create group name mapping
group_names <- c(
  "1" = "Group1: Dietary amino acids & peptides",
  "2" = "Group2: Dietary lipids & nutrients",
  "3" = "Group3: Plant / phenolic / carbohydrate metabolites",
  "4" = "Group4: Environmental xenobiotics",
  "5" = "Group5: Drug / Dietary Stimulants"
)

# Apply group names
results_plot <- results_combined %>%
  mutate(
    group_number = as.character(Group),
    chemical_group_label = ifelse(as.character(Group) %in% names(group_names),
                                  group_names[as.character(Group)],
                                  paste0("Group", Group))
  )

## ---- Forest plot settings ----
outcome_to_plot <- "ABC"  # Change to CERAD, "ABC" or "Braak_Stage"
show_significant_only <- FALSE
limit_per_group <- FALSE
top_n_per_group <- 10

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot)

if (show_significant_only) {
  plot_data_filtered <- plot_data_filtered %>%
    filter(p.value < 0.05)
}

if (limit_per_group) {
  plot_data_filtered <- plot_data_filtered %>%
    group_by(chemical_group_label, APOE_stratum, platform) %>%
    arrange(p.value) %>%
    slice_head(n = top_n_per_group) %>%
    ungroup()
}

## ---- Create feature labels ----
plot_data_filtered <- plot_data_filtered %>%
  mutate(
    feature_label = ifelse(!is.na(CNAME) & CNAME != "" & CNAME != "NA", 
                           CNAME,
                           feature),
    # Create unique identifier combining CNAME and platform
    feature_label_unique = paste0(feature_label, " (", platform, ")")
  )

## ---- Prepare data for plotting ----
plot_data_final <- plot_data_filtered %>%
  mutate(
    group_number = as.numeric(group_number),
    significant = ifelse(p.value < 0.05, "Yes", "No")
  ) %>%
  arrange(group_number, platform, APOE_stratum, desc(p.value))

# Create ordering for features
feature_order <- plot_data_final %>%
  dplyr::select(feature_label_unique, group_number) %>%
  distinct() %>%
  arrange(group_number, feature_label_unique) %>%
  pull(feature_label_unique)

plot_data_final <- plot_data_final %>%
  mutate(feature_label_unique = factor(feature_label_unique, levels = feature_order))

## ---- Create feature labels ----
plot_data_filtered <- plot_data_filtered %>%
  mutate(
    feature_label = ifelse(!is.na(CNAME) & CNAME != "" & CNAME != "NA", 
                           CNAME,
                           feature)
  )

## ---- Prepare data for plotting ----
plot_data_final <- plot_data_filtered %>%
  mutate(
    group_number = as.numeric(group_number),
    significant = ifelse(p.value < 0.05, "Yes", "No")
  ) %>%
  arrange(group_number, platform, APOE_stratum, desc(p.value))

# Create ordering for features (without platform info)
feature_order <- plot_data_final %>%
  dplyr::select(feature_label, group_number) %>%
  distinct() %>%
  arrange(group_number, feature_label) %>%
  pull(feature_label)

plot_data_final <- plot_data_final %>%
  mutate(feature_label = factor(feature_label, levels = feature_order))

## ===== Create Forest Plot =====

if (nrow(plot_data_final) > 0) {
  
  p1 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.7) +
    
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.3,
                   linewidth = 0.6,
                   position = position_dodge(width = 0.6)) +
    
    geom_point(aes(shape = APOE_stratum),
               size = 3,
               position = position_dodge(width = 0.6)) +
    
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "APOE ε4 non-carriers", "APOE_e4_pos" = "APOE ε4 carriers"),
      name = "APOE Status"
    ) +
    
    labs(
      #title = paste0("APOE-Stratified Analysis: ", outcome_to_plot),
      #subtitle = paste0(ifelse(show_significant_only, "Significant features only (p < 0.05)", "All features"),
                        #ifelse(limit_per_group, paste0(" | Top ", top_n_per_group, " per group"), "")),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    
    theme_bw(base_size = 12) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 1, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10, color = "gray30")
    )
  
  print(p1)
  
  output_file <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, ".png"))
  ggsave(output_file, plot = p1,
         width = 6.5,
         height = max(10, nrow(plot_data_filtered)/2 * 0.3),
         limitsize = FALSE)
  
  message("\n========== Forest plot saved to: ==========")
  message(output_file)
  
  ## ===== Compact Version =====
  p2 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = APOE_stratum)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                   height = 0.2,
                   linewidth = 0.5,
                   position = position_dodge(width = 0.5)) +
    geom_point(aes(shape = APOE_stratum),
               size = 2.5,
               position = position_dodge(width = 0.5)) +
    facet_grid(chemical_group_label ~ ., 
               scales = "free_y", 
               space = "free_y", 
               switch = "y") +
    scale_color_manual(
      values = c("APOE_e4_0" = "#27AE60", "APOE_e4_pos" = "#E67E22"),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    scale_shape_manual(
      values = c("APOE_e4_0" = 16, "APOE_e4_pos" = 17),
      labels = c("APOE_e4_0" = "Non-carriers", "APOE_e4_pos" = "Carriers"),
      name = "APOE ε4"
    ) +
    labs(
      #title = paste0("APOE-Stratified: ", outcome_to_plot),
      x = "Odds Ratio (95% CI)",
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 1, hjust = 1),
      strip.placement = "outside",
      strip.background = element_rect(fill = "gray95", color = "gray50"),
      legend.position = "bottom",
      axis.text.y = element_text(size = 8),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.spacing.y = unit(0.1, "lines"),
      plot.title = element_text(face = "bold", size = 12)
    )
  
  print(p2)
  
  output_compact <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, "_compact.jpg"))
  ggsave(output_compact, plot = p2,
         width = 6.5,
         height = max(8, nrow(plot_data_filtered)/2 * 0.25),
         dpi = 300,
         limitsize = FALSE)
  
  message("\n========== Compact forest plot saved to: ==========")
  message(output_compact)
  
} else {
  message("\nWARNING: No data available for forest plot")
}

message("\n========== APOE-stratified analysis complete! ==========")