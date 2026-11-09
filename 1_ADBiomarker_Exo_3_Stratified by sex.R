
## ===== sex stratified ===== ##
## ===== Ordinal logistic regression ===== ##

library(dplyr)
library(stringr)
library(MASS)

## ---- Inputs ----
met_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_for_MWAS_c18.csv"  # wide V1..Vn, 'Sample_ID'
demo_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_demographics.csv" # has Sample_ID + covariates/outcomes
map_path  <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_c18.csv"
out_rdata <- "C:/Working/ADRD/Exogeous/5_development/2_Output_dataset/3_Strat_Sex/Sex_c18_notimputed.RData"
#out_rds   <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Exo_AM_c18_OLR.rds"
out_csv   <- "C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_c18_notimputed.csv"

## ===== Options =====
do_impute <- FALSE   # TRUE = min/2 imputation on features; FALSE = skip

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

## ===== Build analysis dataset =====
keep_first <- c("Sample_ID","ABC","Braak_Stage","CERAD","ADI_NATRANK",
                "Age_MY","race","sex","edu_cat","APOE_e4_count","PMI_MY")
keep_first <- keep_first[keep_first %in% names(merged)]

order_cols <- c(keep_first, exo_cols)
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)
#saveRDS(data2, file = out_rds)
#cat("Saved merged dataset to:\n  ", out_rdata, "\n  ", out_rds, "\n")

## ===== Ordinal logistic models (overall + sex-stratified) =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists (numeric + factor)
covars_num <- c("Age_MY","ADI_NATRANK","PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","edu_cat","APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

# Helper to run all feature ~ marker models on a given dataset
.run_olr_block <- function(df_in, covars_fac_in, stratum_label) {
  rows <- list(); k <- 0L
  for (mk in ad_markers) {
    for (feat in exo_cols) {
      
      vars <- unique(c(mk, feat, covars_num, covars_fac_in))
      cc   <- complete.cases(df_in[, vars, drop=FALSE])
      dfm  <- droplevels(df_in[cc, vars, drop=FALSE])
      if (nrow(dfm) < 10) next
      
      # numeric exposure
      if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- suppressWarnings(as.numeric(dfm[[feat]]))
      if (!is.finite(sd(dfm[[feat]], na.rm=TRUE)) || sd(dfm[[feat]], na.rm=TRUE) == 0) next
      
      # build formula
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
        sex_stratum = stratum_label,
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


## ---- Run: Female-only ----
has_f <- "sex" %in% names(data2) && any(na.omit(as.character(data2$sex)) %in% c("Female","F","female"))
res_female <- NULL
if (has_f) {
  df_f <- subset(data2, as.character(sex) %in% c("Female","F","female"))
  if (nrow(df_f) >= 10) {
    res_female <- .run_olr_block(df_f, covars_fac_in = setdiff(covars_fac, "sex"), stratum_label = "Female")
  }
}

## ---- Run: Male-only ----
has_m <- "sex" %in% names(data2) && any(na.omit(as.character(data2$sex)) %in% c("Male","M","male"))
res_male <- NULL
if (has_m) {
  df_m <- subset(data2, as.character(sex) %in% c("Male","M","male"))
  if (nrow(df_m) >= 10) {
    res_male <- .run_olr_block(df_m, covars_fac_in = setdiff(covars_fac, "sex"), stratum_label = "Male")
  }
}

## ---- Combine & annotate ----
results <- bind_rows(res_female, res_male)
if (is.null(results) || !nrow(results)) stop("No models fit; check missingness and covariates.")

# Map IDs & names
results$Final_Feature_ID <- as.integer(sub("^V","",results$feature))
results <- merge(results,
                 unique(map[,c("Final_Feature_ID","CNAME")]),
                 by="Final_Feature_ID",
                 all.x=TRUE)

# BH within (marker, sex_stratum)
results <- results %>%
  group_by(marker, sex_stratum) %>%
  mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  arrange(sex_stratum, marker, p_adj_BH, p.value)

# Peek
head(results, 20)

## ---- Save ----
# original (strata) replaces your out_csv
write.csv(results, out_csv, row.names = FALSE)

cat("Results written to:\n  ", out_csv, "\n  ")




##hilic##
## ===== sex stratified ===== ##
## ===== Ordinal logistic regression ===== ##

library(dplyr)
library(stringr)
library(MASS)

## ---- Inputs ----
met_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_for_MWAS_hilic.csv"  # wide V1..Vn, 'Sample_ID'
demo_path <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Cleaned_data_demographics.csv" # has Sample_ID + covariates/outcomes
map_path  <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_hilic.csv"
out_rdata <- "C:/Working/ADRD/Exogeous/5_development/2_Output_dataset/3_Strat_Sex/Sex_hilic_notimputed.RData"
#out_rds   <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Exo_AM_hilic_OLR.rds"
out_csv   <- "C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_hilic_notimputed.csv"

## ===== Options =====
do_impute <- FALSE   # TRUE = min/2 imputation on features; FALSE = skip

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

## ===== Build analysis dataset =====
keep_first <- c("Sample_ID","ABC","Braak_Stage","CERAD","ADI_NATRANK",
                "Age_MY","race","sex","edu_cat","APOE_e4_count","PMI_MY")
keep_first <- keep_first[keep_first %in% names(merged)]

order_cols <- c(keep_first, exo_cols)
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)
#saveRDS(data2, file = out_rds)
#cat("Saved merged dataset to:\n  ", out_rdata, "\n  ", out_rds, "\n")


## ===== Remove features with >40% missing values =====
message("\n=== Filtering features by missingness ===")

# Calculate missingness for each feature
na_percent <- sapply(merged[exo_cols], function(x) sum(is.na(x)) / length(x) * 100)

# Identify features to keep (<=40% missing)
features_to_keep <- names(na_percent[na_percent <= 40])

message("Total features before filtering: ", length(exo_cols))
message("Features with >40% missing: ", sum(na_percent > 40))
message("Features kept (<=40% missing): ", length(features_to_keep))

# Update exo_cols to only include features with <=40% missing
exo_cols <- features_to_keep

# Show distribution of missingness
message("\nMissingness distribution:")
message("  0-10% missing: ", sum(na_percent <= 10))
message("  10-20% missing: ", sum(na_percent > 10 & na_percent <= 20))
message("  20-30% missing: ", sum(na_percent > 20 & na_percent <= 30))
message("  30-40% missing: ", sum(na_percent > 30 & na_percent <= 40))
message("  >40% missing: ", sum(na_percent > 40))
## ===== Ordinal logistic models (overall + sex-stratified) =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists (numeric + factor)
covars_num <- c("Age_MY","ADI_NATRANK","PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","edu_cat","APOE_e4_count")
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
      if (all(is.na(dfm[[feat]]))) next  # All NA
      if (any(is.infinite(dfm[[feat]]))) next  # Any infinite values
      if (!is.finite(sd(dfm[[feat]], na.rm=TRUE))) next  # SD is not finite
      if (sd(dfm[[feat]], na.rm=TRUE) == 0) next  # Zero variance
      
      # Step 4: Additional check - remove any remaining NAs in feature
      if (any(is.na(dfm[[feat]]))) {
        dfm <- dfm[!is.na(dfm[[feat]]), ]
        if (nrow(dfm) < 10) next
      }
      
      # Step 5: Check covariates for issues
      # Remove any rows with NA in numeric covariates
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
        sex_stratum = stratum_label,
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


## ---- Run: Female-only ----
has_f <- "sex" %in% names(data2) && any(na.omit(as.character(data2$sex)) %in% c("Female","F","female"))
res_female <- NULL
if (has_f) {
  df_f <- subset(data2, as.character(sex) %in% c("Female","F","female"))
  if (nrow(df_f) >= 10) {
    res_female <- .run_olr_block(df_f, covars_fac_in = setdiff(covars_fac, "sex"), stratum_label = "Female")
  }
}

## ---- Run: Male-only ----
has_m <- "sex" %in% names(data2) && any(na.omit(as.character(data2$sex)) %in% c("Male","M","male"))
res_male <- NULL
if (has_m) {
  df_m <- subset(data2, as.character(sex) %in% c("Male","M","male"))
  if (nrow(df_m) >= 10) {
    res_male <- .run_olr_block(df_m, covars_fac_in = setdiff(covars_fac, "sex"), stratum_label = "Male")
  }
}

## ---- Combine & annotate ----
results <- bind_rows(res_female, res_male)
if (is.null(results) || !nrow(results)) stop("No models fit; check missingness and covariates.")

# Map IDs & names
results$Final_Feature_ID <- as.integer(sub("^V","",results$feature))
results <- merge(results,
                 unique(map[,c("Final_Feature_ID","CNAME")]),
                 by="Final_Feature_ID",
                 all.x=TRUE)

# BH within (marker, sex_stratum)
results <- results %>%
  group_by(marker, sex_stratum) %>%
  mutate(p_adj_BH = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  arrange(sex_stratum, marker, p_adj_BH, p.value)

# Peek
head(results, 20)


message("\n=== Conducting sex difference tests ===")

## ===== Z-test for Sex Differences in Coefficients =====

message("\n=== Conducting sex difference tests ===")

# Use the results dataframe which already has CNAME
# Split by sex_stratum
res_female_with_cname <- results %>%
  filter(sex_stratum == "Female")

res_male_with_cname <- results %>%
  filter(sex_stratum == "Male")

# Check if we have both
if (nrow(res_female_with_cname) > 0 && nrow(res_male_with_cname) > 0) {
  
  # Combine for comparison
  sex_comparison <- res_female_with_cname %>%
    inner_join(
      res_male_with_cname,
      by = c("marker", "feature", "Final_Feature_ID", "CNAME"),
      suffix = c("_female", "_male")
    )
  
  message("Features to compare: ", nrow(sex_comparison))
  
  ## ---- Calculate Z-test for difference FOR EACH CHEMICAL ----
  sex_comparison <- sex_comparison %>%
    mutate(
      # Convert OR back to log scale (beta)
      beta_female = log(OR_female),
      beta_male = log(OR_male),
      
      # Calculate SE from OR and CI
      se_female = (log(CI_high_female) - log(CI_low_female)) / (2 * 1.96),
      se_male = (log(CI_high_male) - log(CI_low_male)) / (2 * 1.96),
      
      # Z-test for difference in betas (THIS IS THE P-VALUE FOR EACH CHEMICAL)
      z_diff = (beta_female - beta_male) / sqrt(se_female^2 + se_male^2),
      p_diff_chemical = 2 * pnorm(-abs(z_diff)),  # P-value for sex difference for this chemical
      
      # Effect size metrics
      OR_ratio = OR_female / OR_male,
      beta_diff = beta_female - beta_male,
      
      # Direction of effect
      stronger_in = case_when(
        p_diff_chemical >= 0.05 ~ "No difference",
        OR_female > OR_male ~ "Female",
        OR_male > OR_female ~ "Male",
        TRUE ~ "No difference"
      )
    )
  
  ## ---- Adjust p-values (FDR correction within each marker) ----
  sex_comparison <- sex_comparison %>%
    group_by(marker) %>%
    mutate(
      p_diff_chemical_adj_BH = p.adjust(p_diff_chemical, method = "BH")
    ) %>%
    ungroup() %>%
    arrange(marker, p_diff_chemical)
  
  ## ---- Save ALL results (no filtering) ----
  out_sex_diff <- sub("\\.csv$", "_SexDifference.csv", out_csv)
  write.csv(sex_comparison, out_sex_diff, row.names = FALSE)
  
  message("\nAll sex difference test results saved to:\n  ", out_sex_diff)
  message("Total rows exported: ", nrow(sex_comparison))
  
  ## ---- Summary statistics ----
  message("\n=== Summary of Sex Differences by Marker ===")
  summary_by_marker <- sex_comparison %>%
    group_by(marker) %>%
    summarise(
      n_total_chemicals = n(),
      n_sig_diff_nominal = sum(p_diff_chemical < 0.05, na.rm=TRUE),
      n_sig_diff_adjusted = sum(p_diff_chemical_adj_BH < 0.05, na.rm=TRUE),
      n_stronger_female = sum(stronger_in == "Female", na.rm=TRUE),
      n_stronger_male = sum(stronger_in == "Male", na.rm=TRUE),
      pct_sig_nominal = round(100 * n_sig_diff_nominal / n_total_chemicals, 1),
      .groups = "drop"
    )
  
  print(summary_by_marker)
  
  message("\n=== Column names in output file ===")
  message(paste(names(sex_comparison), collapse = ", "))
  
} else {
  message("\nWARNING: Cannot perform sex difference test - missing female or male results")
}

message("\n========== Sex-stratified analysis complete! ==========")



## ===== Forest Plot for Sex-Stratified Results =====
library(ggplot2)

## ---- Setup for Forest Plot ----
# You'll need the chemical group mapping file
map_path_c18 <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_c18.csv"
map_path_hilic <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_hilic.csv"

# Load both mapping files
map_c18 <- read.csv(map_path_c18)
map_hilic <- read.csv(map_path_hilic)

# Combine mapping files and add chemical_group
map_combined <- bind_rows(
  map_c18 %>% mutate(platform = "c18"),
  map_hilic %>% mutate(platform = "hilic")
) %>%
  dplyr::select(Final_Feature_ID, CNAME, chemical_group = Group) %>%
  distinct()

## ---- Load results from both platforms ----
results_c18 <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_c18_notimputed.csv")
results_hilic <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_hilic_notimputed.csv")

# Combine results
results_combined <- bind_rows(
  results_c18 %>% mutate(platform = "c18"),
  results_hilic %>% mutate(platform = "hilic")
)

## ---- Merge with chemical group info ----
results_plot <- results_combined %>%
  left_join(map_combined %>% dplyr::select(Final_Feature_ID, chemical_group), 
            by = "Final_Feature_ID")

## ---- Create group name mapping ----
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

## ---- Filter options ----
outcome_to_plot <- "ABC"  # Change to "CERAD", "ABC" or "Braak_Stage" as needed
show_significant_only <- FALSE  # TRUE = only p < 0.05
limit_per_group <- FALSE         # Limit features per group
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
    group_by(chemical_group_label, sex_stratum) %>%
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
  # Sort by group number, then by p-value within each group
  arrange(group_number, sex_stratum, desc(p.value)) %>%
  # Create a unique feature identifier that combines feature and group
  mutate(feature_id = paste0(feature_label, "_", group_number))

# Create ordering for features (alphabetical within group)
feature_order <- plot_data_final %>%
  dplyr::select(feature_id, feature_label, group_number, chemical_group_label) %>%
  distinct() %>%
  arrange(group_number, feature_label) %>%
  pull(feature_id)

plot_data_final <- plot_data_final %>%
  mutate(feature_id = factor(feature_id, levels = feature_order))

## ===== Create Forest Plot =====
output_dir <- paste0("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/", outcome_to_plot)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

p1 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = sex_stratum)) +
  # Reference line at OR = 1
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.7) +
  
  # Confidence intervals
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                 height = 0.3,
                 linewidth = 0.6,
                 position = position_dodge(width = 0.6)) +
  
  # Point estimates
  geom_point(aes(shape = sex_stratum),
             size = 3,
             position = position_dodge(width = 0.6)) +
  
  # Facet by chemical group
  facet_grid(chemical_group_label ~ ., 
             scales = "free_y", 
             space = "free_y", 
             switch = "y") +
  
  # Colors
  scale_color_manual(
    values = c("Female" = "#E74C3C", "Male" = "#3498DB"),
    name = "Sex"
  ) +
  
  # Shapes
  scale_shape_manual(
    values = c("Female" = 16, "Male" = 17),
    name = "Sex"
  ) +
  
  # Labels
  labs(
    #title = paste0("Sex-Stratified Analysis: ", outcome_to_plot),
    #subtitle = paste0(ifelse(show_significant_only, "Significant features only (p < 0.05)", "All features"),
                      #ifelse(limit_per_group, paste0(" | Top ", top_n_per_group, " per group"), "")),
    x = "Odds Ratio (95% CI)",
    y = NULL
  ) +
  
  # Theme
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

# Save plot
output_file <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, ".png"))
ggsave(output_file, plot = p1,
       width = 10,
       height = max(10, nrow(plot_data_filtered)/2 * 0.3),
       limitsize = FALSE)

message("\n========== Forest plot saved to: ==========")
message(output_file)

## ===== Create Compact Version =====
p2 <- ggplot(plot_data_final, aes(x = OR, y = feature_label, color = sex_stratum)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                 height = 0.2,
                 linewidth = 0.5,
                 position = position_dodge(width = 0.5)) +
  geom_point(aes(shape = sex_stratum),
             size = 2.5,
             position = position_dodge(width = 0.5)) +
  facet_grid(chemical_group_label ~ ., 
             scales = "free_y", 
             space = "free_y", 
             switch = "y") +
  scale_color_manual(
    values = c("Female" = "#E74C3C", "Male" = "#3498DB"),
    name = "Sex"
  ) +
  scale_shape_manual(
    values = c("Female" = 16, "Male" = 17),
    name = "Sex"
  ) +
  labs(
    #title = paste0("Sex-Stratified: ", outcome_to_plot),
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

# Save compact plot
output_compact <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, "_compact.jpg"))
ggsave(output_compact, plot = p2,
       width = 6,
       height = max(8, nrow(plot_data_filtered)/2 * 0.25),
       dpi = 300,
       limitsize = FALSE)

message("\n========== Compact forest plot saved to: ==========")
message(output_compact)

## ===== Summary statistics =====
summary_sex <- plot_data_final %>%
  group_by(chemical_group_label, sex_stratum) %>%
  summarise(
    n_features = n(),
    n_sig = sum(significant == "Yes"),
    mean_OR = mean(OR, na.rm = TRUE),
    median_OR = median(OR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(chemical_group_label, sex_stratum)

message("\n========== Summary by Chemical Group and Sex ==========")
print(summary_sex)

message("\n========== Complete! ==========")
