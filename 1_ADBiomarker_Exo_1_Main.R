# ---- Project paths ---------------------------------------------------------
# Run from the repository root, or set BRAIN_EXPOSOMICS_ROOT to the directory
# containing 1_Input_dataset, 2_Output_dataset, 3_Results, 4_WMAS, etc.
project_root <- normalizePath(Sys.getenv("BRAIN_EXPOSOMICS_ROOT", unset = "."),
                              winslash = "/", mustWork = TRUE)
project_path <- function(path) file.path(project_root, path)



## ===== Ordinal logistic regression ===== ##
## ===== c18 ===== ##
library(dplyr)
library(stringr)
library(MASS)

## ---- Inputs ----
met_path <- project_path("1_Input_dataset/1_Main/Cleaned_data_for_MWAS_c18.csv")  # wide V1..Vn, 'Sample_ID'
demo_path <- project_path("1_Input_dataset/1_Main/Cleaned_data_demographics.csv") # has Sample_ID + covariates/outcomes
map_path  <- project_path("1_Input_dataset/1_Main/Chemical_Feature_Mapping_c18.csv")
out_rdata <- project_path("2_Output_dataset/1_Main/Main_c18_imputed.RData")
dir.create(dirname(out_rdata), recursive = TRUE, showWarnings = FALSE)
#out_rds   <- project_path("2_Output_dataset/1_Main/Main_c18.rds")
out_csv   <- project_path("3_Results/1_Main/Main_c18_imputed.csv")

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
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

order_cols <- c(keep_first, exo_cols, setdiff(names(merged), c(keep_first, exo_cols)))
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)
#saveRDS(data2, file = out_rds)
#cat("Saved merged dataset to:\n  ", out_rdata, "\n  ", out_rds, "\n")

## ===== Ordinal logistic models =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists for modeling (Year not included here; add if you have it)
covars_num <- c("Age_MY","ADI_NATRANK", "PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","sex","edu_cat","APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

rows <- list(); k <- 0L

for (mk in ad_markers) {
  for (feat in exo_cols) {
    
    vars <- unique(c(mk, feat, covars_num, covars_fac))
    cc   <- complete.cases(data2[, vars, drop=FALSE])
    dfm  <- data2[cc, vars, drop=FALSE]
    if (nrow(dfm) < 10) next
    
    if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- as.numeric(dfm[[feat]])
    if (sd(dfm[[feat]], na.rm=TRUE) == 0) next
    
    fml <- as.formula(paste(mk, "~", feat,"+", paste(covars_num, collapse=" + "),"+", paste(covars_fac, collapse=" + ")))
    
    fit <- try(polr(fml, data=dfm, Hess=TRUE, na.action=na.omit), silent=TRUE)
    if (inherits(fit, "try-error")) next
    
    beta <- fit$coefficients[feat]
    se   <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
    if (is.na(se)) next
    
    OR     <- exp(beta)
    CI_low <- exp(beta - 1.96*se)
    CI_high<- exp(beta + 1.96*se)
    z      <- beta/se
    p      <- 2*pnorm(-abs(z))
    
    k <- k + 1L
    rows[[k]] <- data.frame(
      marker  = mk,
      feature = feat,
      OR = OR, CI_low = CI_low, CI_high = CI_high,
      z = z, p.value = p,
      stringsAsFactors = FALSE
    )
  }
}

if (length(rows) == 0) stop("No models fit; check missingness and covariates.")

results <- bind_rows(rows)

## Merge IDs and names
results$Final_Feature_ID <- as.integer(sub("^V","",results$feature))
results <- merge(results,
                 unique(map[,c("Final_Feature_ID","CNAME")]),
                 by="Final_Feature_ID",
                 all.x=TRUE)

results <- results %>%
  group_by(marker) %>%
  mutate(p_adj_BH = p.adjust(p.value, method="BH")) %>%
  ungroup() %>%
  arrange(marker, p_adj_BH, p.value)

head(results, 20)

## Save results
write.csv(results, out_csv, row.names = FALSE)
cat("Results written to:\n  ", out_csv, "\n")


## ===== hilic ===== ##
library(dplyr)
library(stringr)
library(MASS)

## ---- Inputs ----
met_path <- project_path("1_Input_dataset/1_Main/Cleaned_data_for_MWAS_hilic.csv")  # wide V1..Vn, 'Sample_ID'
demo_path <- project_path("1_Input_dataset/1_Main/Cleaned_data_demographics.csv") # has Sample_ID + covariates/outcomes
map_path  <- project_path("1_Input_dataset/1_Main/Chemical_Feature_Mapping_hilic.csv")
out_rdata <- project_path("2_Output_dataset/1_Main/Main_hilic_imputed.RData")
dir.create(dirname(out_rdata), recursive = TRUE, showWarnings = FALSE)
#out_rds   <- project_path("2_Output_dataset/1_Main/Main_hilic.rds")
out_csv   <- project_path("3_Results/1_Main/Main_hilic_imputed.csv")

dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
## ===== Options =====
do_impute <- TRUE   # TRUE = min/2 imputation on features; FALSE = skip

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

order_cols <- c(keep_first, exo_cols, setdiff(names(merged), c(keep_first, exo_cols)))
data2 <- merged[, order_cols]

## ===== Save big object =====
save(data2, file = out_rdata)
#saveRDS(data2, file = out_rds)
#cat("Saved merged dataset to:\n  ", out_rdata, "\n  ", out_rds, "\n")

## ===== Ordinal logistic models =====
ad_markers <- intersect(c("ABC","Braak_Stage","CERAD"), names(data2))
stopifnot(length(ad_markers) > 0)

# Covariate lists for modeling (Year not included here; add if you have it)
covars_num <- c("Age_MY","ADI_NATRANK", "PMI_MY")
covars_num <- covars_num[!is.na(covars_num) & covars_num %in% names(data2)]
for (v in covars_num) data2[[v]] <- suppressWarnings(as.numeric(data2[[v]]))

covars_fac <- c("race","sex","edu_cat","APOE_e4_count")
covars_fac <- covars_fac[covars_fac %in% names(data2)]

rows <- list(); k <- 0L

for (mk in ad_markers) {
  for (feat in exo_cols) {
    
    vars <- unique(c(mk, feat, covars_num, covars_fac))
    cc   <- complete.cases(data2[, vars, drop=FALSE])
    dfm  <- data2[cc, vars, drop=FALSE]
    if (nrow(dfm) < 10) next
    
    if (!is.numeric(dfm[[feat]])) dfm[[feat]] <- as.numeric(dfm[[feat]])
    if (sd(dfm[[feat]], na.rm=TRUE) == 0) next
    
    fml <- as.formula(paste(mk, "~", feat,"+", paste(covars_num, collapse=" + "),"+", paste(covars_fac, collapse=" + ")))
    
    fit <- try(polr(fml, data=dfm, Hess=TRUE, na.action=na.omit), silent=TRUE)
    if (inherits(fit, "try-error")) next
    
    beta <- fit$coefficients[feat]
    se   <- suppressWarnings(sqrt(diag(vcov(fit)))[feat])
    if (is.na(se)) next
    
    OR     <- exp(beta)
    CI_low <- exp(beta - 1.96*se)
    CI_high<- exp(beta + 1.96*se)
    z      <- beta/se
    p      <- 2*pnorm(-abs(z))
    
    k <- k + 1L
    rows[[k]] <- data.frame(
      marker  = mk,
      feature = feat,
      OR = OR, CI_low = CI_low, CI_high = CI_high,
      z = z, p.value = p,
      stringsAsFactors = FALSE
    )
  }
}

if (length(rows) == 0) stop("No models fit; check missingness and covariates.")

results <- bind_rows(rows)

## Merge IDs and names
results$Final_Feature_ID <- as.integer(sub("^V","",results$feature))
results <- merge(results,
                 unique(map[,c("Final_Feature_ID","CNAME")]),
                 by="Final_Feature_ID",
                 all.x=TRUE)

results <- results %>%
  group_by(marker) %>%
  mutate(p_adj_BH = p.adjust(p.value, method="BH")) %>%
  ungroup() %>%
  arrange(marker, p_adj_BH, p.value)

head(results, 20)

## Save results
write.csv(results, out_csv, row.names = FALSE)
cat("Results written to:\n  ", out_csv, "\n")
