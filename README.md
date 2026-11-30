# Brain Exposomics Reveals Dietary Lipids Linked to Reduced Alzheimer's Disease Neuropathology

## 1. Project Overview

This repository contains R scripts for the statistical analyses and data visualization of a brain exposomics study investigating the associations between exogenous chemicals detected in postmortem human brain tissue and Alzheimer's disease (AD) neuropathology.

The analytical workflow includes:

- Associations between individual exogenous chemicals and AD neuropathology.
- Stratified analyses by sex and APOE ε4 carrier status.
- Metabolome-wide association studies (MWAS).
- Metabolic pathway enrichment analysis.
- Visualization of statistical associations, metabolic pathways, and shared metabolomic signatures.


## 2. Data Description and Availability

### Study Population

The study utilized postmortem human brain tissue and corresponding demographic and neuropathological data from the Emory Goizueta Alzheimer's Disease Research Center (ADRC).

### Input Datasets

The analytical scripts require the following input datasets:

| Dataset | Description |
|---|---|
| Metabolomics data | Untargeted metabolomics feature intensities measured using C18 and hydrophilic interaction liquid chromatography (HILIC) platforms. |
| Demographic and clinical data | Participant characteristics, neuropathological assessments, and covariates used in statistical models. |
| Chemical-feature mapping | Mapping between identified exogenous chemicals and their corresponding metabolomics feature identifiers. |
| Duplicate feature information | Information used to identify and exclude repeated mass spectral features from MWAS. |
| Selected exogenous chemicals | Lists of chemicals selected for subsequent MWAS based on the primary association analyses. |
| Metabolomics feature metadata | Feature identifiers, mass-to-charge ratios (m/z), and retention times used for pathway enrichment analysis. |
| Visualization datasets | Processed statistical results and annotated metabolites used to generate figures. |

### Key Neuropathological Outcomes

- **ABC score:** Alzheimer's disease neuropathologic change (ADNC).
- **Braak stage:** Neurofibrillary tangle pathology.
- **CERAD score:** Neuritic plaque density assessed using the Consortium to Establish a Registry for Alzheimer's Disease scoring system.

### Data Availability

Individual-level metabolomics, demographic, and neuropathological data are not included in this code repository.

Data access information:

## 3. Software Requirements and Dependencies

All statistical analyses and visualizations were conducted using R.

**R version:**

The primary R packages used in this repository include:

| Package | Application |
|---|---|
| `dplyr` | Data manipulation and processing |
| `stringr` | String processing and variable harmonization |
| `MASS` | Ordinal logistic regression |
| `metapone` | Metabolic pathway enrichment analysis |
| `ggplot2` | Statistical data visualization |
| `tidyverse` | Data processing and manipulation |
| `circlize` | Circular heatmap visualization |
| `ComplexHeatmap` | Heatmap visualization and legends |
| `readr` | Data import |
| `grid` | Graphical layout and customization |

Required packages can be installed using the following commands:

```r
install.packages(c(
  "dplyr",
  "stringr",
  "MASS",
  "ggplot2",
  "tidyverse",
  "circlize",
  "readr"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "metapone",
  "ComplexHeatmap"
))
```

The `grid` package is included with R.

## 4. Analytical Workflow

### Step 1. Data Preparation and Primary Association Analysis

Metabolomics and demographic datasets are harmonized and merged using unique sample identifiers. Exogenous chemical features are identified using the corresponding chemical-feature mapping files.

Ordinal logistic regression models are used to investigate associations between individual exogenous chemicals and AD neuropathological outcomes, including ABC score, Braak stage, and CERAD score.

Associations are reported as odds ratios (ORs) with 95% confidence intervals (CIs). The scripts also calculate Benjamini–Hochberg-adjusted p-values to account for multiple comparisons.

**Script:** `1_ADBiomarker_Exo_1_Main.R`

### Step 2. Stratified Analyses

Stratified ordinal logistic regression models are used to examine potential differences in chemical–neuropathology associations by:

- Sex (female vs. male).
- APOE ε4 carrier status (carriers vs. non-carriers).

Z-tests are used to evaluate differences in regression coefficients between strata.

**Scripts:**

- `1_ADBiomarker_Exo_3_Stratified by sex.R`
- `1_ADBiomarker_Exo_4_Stratified by APOE.R`

### Step 3. Metabolome-Wide Association Studies

MWAS are conducted using multivariable linear regression to identify metabolic features associated with selected exogenous chemicals.

Identified exogenous chemical features and repeated mass spectral features are excluded from the MWAS outcome feature sets. Analyses are conducted across both C18 and HILIC platforms, including within-platform and cross-platform associations.

Benjamini–Hochberg correction is applied to account for multiple comparisons.

**Script:** `2_MWAS_Exo_Main_updated.R`

### Step 4. Metabolic Pathway Enrichment Analysis

MWAS results are matched with the corresponding metabolomics feature metadata, including m/z and retention time.

Metabolic pathway enrichment analysis is performed using the Metapone R package to identify biological pathways associated with selected exogenous chemicals.

**Script:** `2_MWAS_Exo_Main_updated.R`

### Step 5. Data Visualization

Statistical results and metabolic pathway enrichment results are visualized using forest plots, pathway plots, and circular heatmaps.

**Scripts:**

- `plot_stratification by sex_group 2 only.R`
- `plot_stratification by APOE_group 2 only.R`
- `plot_pathway visualization.R`
- `plot_circle heat map_with legend.R`
