# ---- Project paths ---------------------------------------------------------
# Run from the repository root, or set BRAIN_EXPOSOMICS_ROOT to the directory
# containing 1_Input_dataset, 2_Output_dataset, 3_Results, 4_WMAS, etc.
project_root <- normalizePath(Sys.getenv("BRAIN_EXPOSOMICS_ROOT", unset = "."),
                              winslash = "/", mustWork = TRUE)
project_path <- function(path) file.path(project_root, path)

library(dplyr)
library(ggplot2)
library(metapone)

######=======ANALYZE AND PRIORITIZE ALL PATHWAY RESULTS=======######
####################################################################

# Directory with metapone results
metapone_dir <- project_path("4_WMAS/3_Pathway_Enrichment/Metapone_Results/")

# Get all pathway result files (not the SIGNIFICANT ones, get the full pathway files)
pathway_files <- list.files(metapone_dir, pattern = "_metapone_.*_pathways\\.csv$", full.names = TRUE)

if (length(pathway_files) == 0) {
  stop("No pathway result files found! Make sure you've run the metapone analysis first.")
}

cat("=== FOUND", length(pathway_files), "PATHWAY RESULT FILES ===\n\n")

# Create summary directory
summary_dir <- paste0(metapone_dir, "Summaries/")
if (!dir.exists(summary_dir)) {
  dir.create(summary_dir, recursive = TRUE)
}

# Storage for overall statistics
all_stats <- list()

# Process each file
for (file_idx in seq_along(pathway_files)) {
  file_path <- pathway_files[file_idx]
  file_name <- basename(file_path)
  
  cat("\n[", file_idx, "/", length(pathway_files), "] Processing:", file_name, "\n")
  
  # Extract chemical info from filename
  # Format: {exp_platform}_{feature}_{chemical}_vs_{out_platform}_metapone_{mode}_pathways.csv
  base_name <- sub("_metapone_.*", "", file_name)
  parts <- strsplit(base_name, "_vs_")[[1]]
  
  exp_info <- parts[1]
  out_platform <- parts[2]
  
  exp_parts <- strsplit(exp_info, "_")[[1]]
  exp_platform <- exp_parts[1]
  exp_feature <- exp_parts[2]
  chemical_name <- paste(exp_parts[3:length(exp_parts)], collapse = "_")
  
  # Read pathway results
  pathway_results <- read.csv(file_path)
  
  # Add pathway names if they're not already a column
  if (!"pathway_name" %in% names(pathway_results)) {
    pathway_results$pathway_name <- rownames(pathway_results)
  }
  
  # Get significant pathways
  sig_pathways <- pathway_results %>%
    filter(adjust.p < 0.05) %>%
    arrange(adjust.p, p_value)
  
  n_sig <- nrow(sig_pathways)
  
  cat("  Significant pathways (FDR < 0.05):", n_sig, "\n")
  
  if (n_sig == 0) {
    cat("  No significant pathways. Skipping detailed analysis.\n")
    next
  }
  
  # Create chemical-specific directory
  chem_dir <- paste0(summary_dir, exp_platform, "_", exp_feature, "_", chemical_name, "/")
  if (!dir.exists(chem_dir)) {
    dir.create(chem_dir, recursive = TRUE)
  }
  
  ##== QUALITY TIERS ==##
  
  # Tier 1: Extremely significant with good coverage
  tier1 <- sig_pathways %>%
    filter(adjust.p < 0.01, 
           n_significant_metabolites >= 5,
           n_mapped_metabolites >= 8) %>%
    arrange(adjust.p)
  
  # Tier 2: Very significant with moderate coverage
  tier2 <- sig_pathways %>%
    filter(adjust.p < 0.02,
           n_significant_metabolites >= 3,
           n_mapped_metabolites >= 5) %>%
    filter(!pathway_name %in% tier1$pathway_name) %>%
    arrange(adjust.p)
  
  # Tier 3: Remaining significant
  tier3 <- sig_pathways %>%
    filter(!pathway_name %in% c(tier1$pathway_name, tier2$pathway_name)) %>%
    arrange(adjust.p)
  
  cat("  Tier 1 (highest confidence):", nrow(tier1), "\n")
  cat("  Tier 2 (high confidence):", nrow(tier2), "\n")
  cat("  Tier 3 (moderate confidence):", nrow(tier3), "\n")
  
  # Save tiers
  if (nrow(tier1) > 0) {
    write.csv(tier1, paste0(chem_dir, "TIER1_HIGHEST_CONFIDENCE.csv"), row.names = FALSE)
  }
  if (nrow(tier2) > 0) {
    write.csv(tier2, paste0(chem_dir, "TIER2_HIGH_CONFIDENCE.csv"), row.names = FALSE)
  }
  if (nrow(tier3) > 0) {
    write.csv(tier3, paste0(chem_dir, "TIER3_MODERATE_CONFIDENCE.csv"), row.names = FALSE)
  }
  
  ##== PATHWAY THEMES ==##
  
  pathway_themes <- sig_pathways %>%
    mutate(
      theme = case_when(
        grepl("amino acid|alanine|glycine|serine|threonine|methionine|cysteine|tryptophan|tyrosine|phenylalanine|leucine|isoleucine|valine|lysine|arginine|histidine|proline|glutamate|glutamine|aspartate|asparagine", 
              pathway_name, ignore.case = TRUE) ~ "Amino Acid Metabolism",
        grepl("fatty acid|lipid|acyl|glycerol|phospholipid|sphingo|cholesterol|steroid|lysophosphatidic", 
              pathway_name, ignore.case = TRUE) ~ "Lipid Metabolism",
        grepl("glucose|glycolysis|gluconeogenesis|pentose|fructose|galactose|mannose|lactose|trehalose|carbohydrate|sugar|hexose", 
              pathway_name, ignore.case = TRUE) ~ "Carbohydrate Metabolism",
        grepl("nucleotide|purine|pyrimidine|DNA|RNA", 
              pathway_name, ignore.case = TRUE) ~ "Nucleotide Metabolism",
        grepl("oxidative|TCA|citric|krebs|electron|ATP|respiration|mitochondrial", 
              pathway_name, ignore.case = TRUE) ~ "Energy Metabolism",
        grepl("signal|receptor|insulin|growth|hormone|neurotransmitter|epo|transporters|synapse", 
              pathway_name, ignore.case = TRUE) ~ "Signaling Pathways",
        grepl("xenobiotic|drug|detoxification|cytochrome|metabolism of", 
              pathway_name, ignore.case = TRUE) ~ "Xenobiotic/Drug Metabolism",
        grepl("vitamin|folate|retinol|thiamine|biotin|riboflavin|b9|b6", 
              pathway_name, ignore.case = TRUE) ~ "Vitamin/Cofactor Metabolism",
        grepl("nitrogen|ammonia|urea|nitric", 
              pathway_name, ignore.case = TRUE) ~ "Nitrogen Metabolism",
        grepl("disease|parkinson|alzheimer", 
              pathway_name, ignore.case = TRUE) ~ "Disease Pathways",
        TRUE ~ "Other Metabolism"
      )
    )
  
  theme_summary <- pathway_themes %>%
    group_by(theme) %>%
    summarise(
      n_pathways = n(),
      median_FDR = median(adjust.p),
      min_FDR = min(adjust.p)
    ) %>%
    arrange(desc(n_pathways))
  
  write.csv(pathway_themes, paste0(chem_dir, "PATHWAYS_WITH_THEMES.csv"), row.names = FALSE)
  write.csv(theme_summary, paste0(chem_dir, "THEME_SUMMARY.csv"), row.names = FALSE)
  
  ##== TOP 20 ==##
  
  top20 <- sig_pathways %>%
    head(20) %>%
    mutate(
      p_display = ifelse(p_value == 0, "<0.001", format(p_value, scientific = TRUE, digits = 2)),
      fdr_display = format(adjust.p, scientific = TRUE, digits = 2)
    )
  
  write.csv(top20, paste0(chem_dir, "TOP20_FOR_PUBLICATION.csv"), row.names = FALSE)
  
  ##== VISUALIZATIONS ==##
  
  tryCatch({
    # 1. Bar plot of top 30 pathways
    n_plot <- min(30, nrow(sig_pathways))
    plot_data <- sig_pathways %>%
      head(n_plot) %>%
      mutate(
        pathway_short = ifelse(nchar(pathway_name) > 45, 
                               paste0(substr(pathway_name, 1, 42), "..."),
                               pathway_name),
        neg_log_fdr = -log10(adjust.p + 1e-300)
      )
    
    p1 <- ggplot(plot_data, aes(x = reorder(pathway_short, neg_log_fdr), y = neg_log_fdr)) +
      geom_col(aes(fill = n_significant_metabolites), color = "black", size = 0.3) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", size = 1) +
      geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "darkred", size = 1) +
      scale_fill_gradient(low = "lightblue", high = "darkblue", name = "Sig.\nMetabolites") +
      coord_flip() +
      labs(
        title = paste0("Top ", n_plot, " Enriched Pathways - ", chemical_name),
        subtitle = "Dashed lines: FDR = 0.05 (red) and 0.01 (dark red)",
        x = "Pathway",
        y = "-log10(FDR-adjusted p-value)"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.y = element_text(size = 8),
        plot.title = element_text(face = "bold", size = 11),
        legend.position = "right"
      )
    
    ggsave(paste0(chem_dir, "Top_Pathways_Barplot.pdf"), p1, width = 12, height = 10)
    ggsave(paste0(chem_dir, "Top_Pathways_Barplot.png"), p1, width = 12, height = 10, dpi = 300)
    
    # 2. Theme pie chart (only if multiple themes)
    if (nrow(theme_summary) > 1) {
      p2 <- ggplot(theme_summary, aes(x = "", y = n_pathways, fill = theme)) +
        geom_bar(stat = "identity", width = 1, color = "white") +
        coord_polar("y", start = 0) +
        labs(
          title = paste0("Pathway Themes - ", chemical_name),
          fill = "Theme"
        ) +
        theme_void() +
        theme(
          plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
          legend.position = "right"
        )
      
      ggsave(paste0(chem_dir, "Pathway_Themes.pdf"), p2, width = 10, height = 8)
      ggsave(paste0(chem_dir, "Pathway_Themes.png"), p2, width = 10, height = 8, dpi = 300)
    }
    
    # 3. Scatter plot
    p3 <- ggplot(sig_pathways, aes(x = n_mapped_metabolites, y = -log10(adjust.p + 1e-300))) +
      geom_point(aes(size = n_significant_metabolites, color = n_significant_metabolites), alpha = 0.6) +
      scale_color_gradient(low = "lightblue", high = "darkred", name = "Significant\nMetabolites") +
      scale_size_continuous(name = "Significant\nMetabolites", range = c(2, 10)) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
      geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "darkred") +
      labs(
        title = paste0("Pathway Enrichment - ", chemical_name),
        x = "Number of Mapped Metabolites",
        y = "-log10(FDR-adjusted p-value)"
      ) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"))
    
    ggsave(paste0(chem_dir, "Significance_vs_Coverage.pdf"), p3, width = 10, height = 8)
    ggsave(paste0(chem_dir, "Significance_vs_Coverage.png"), p3, width = 10, height = 8, dpi = 300)
    
  }, error = function(e) {
    cat("  Warning: Could not create plots:", e$message, "\n")
  })
  
  ##== STORE STATISTICS ==##
  
  all_stats[[file_idx]] <- data.frame(
    file = file_name,
    exposure_platform = exp_platform,
    exposure_feature = exp_feature,
    chemical_name = chemical_name,
    outcome_platform = out_platform,
    n_sig_pathways = n_sig,
    n_tier1 = nrow(tier1),
    n_tier2 = nrow(tier2),
    n_tier3 = nrow(tier3),
    top_pathway = sig_pathways$pathway_name[1],
    top_pathway_fdr = sig_pathways$adjust.p[1],
    dominant_theme = if(nrow(theme_summary) > 0) theme_summary$theme[1] else NA,
    stringsAsFactors = FALSE
  )
}

##== OVERALL SUMMARY ==##

cat("\n\n========================================\n")
cat("CREATING OVERALL SUMMARY\n")
cat("========================================\n")

# Combine statistics
overall_stats <- bind_rows(all_stats)
write.csv(overall_stats, paste0(summary_dir, "00_OVERALL_STATISTICS.csv"), row.names = FALSE)

cat("\n=== OVERALL SUMMARY ===\n")
cat("Total chemicals analyzed:", nrow(overall_stats), "\n")
cat("Chemicals with significant pathways:", sum(overall_stats$n_sig_pathways > 0), "\n")
cat("Total significant pathways:", sum(overall_stats$n_sig_pathways), "\n")
cat("Median pathways per chemical:", median(overall_stats$n_sig_pathways), "\n")
cat("Range:", min(overall_stats$n_sig_pathways), "to", max(overall_stats$n_sig_pathways), "\n\n")

# Top chemicals by pathway count
cat("Top 10 chemicals by number of significant pathways:\n")
top_chems <- overall_stats %>%
  arrange(desc(n_sig_pathways)) %>%
  head(10) %>%
  select(chemical_name, exposure_platform, outcome_platform, n_sig_pathways, n_tier1)

print(top_chems)

##== COMBINED PATHWAY FREQUENCY ==##

cat("\n\n========================================\n")
cat("ANALYZING PATHWAY FREQUENCY ACROSS CHEMICALS\n")
cat("========================================\n")

# Collect all significant pathways
all_sig_pathways <- list()

for (file_path in pathway_files) {
  file_name <- basename(file_path)
  base_name <- sub("_metapone_.*", "", file_name)
  parts <- strsplit(base_name, "_vs_")[[1]]
  exp_info <- parts[1]
  exp_parts <- strsplit(exp_info, "_")[[1]]
  chemical_name <- paste(exp_parts[3:length(exp_parts)], collapse = "_")
  
  pathway_results <- read.csv(file_path)
  
  if (!"pathway_name" %in% names(pathway_results)) {
    pathway_results$pathway_name <- rownames(pathway_results)
  }
  
  sig_pathways <- pathway_results %>%
    filter(adjust.p < 0.05) %>%
    mutate(
      chemical = chemical_name,
      exposure_platform = exp_parts[1],
      exposure_feature = exp_parts[2],
      outcome_platform = parts[2]
    )
  
  if (nrow(sig_pathways) > 0) {
    all_sig_pathways[[length(all_sig_pathways) + 1]] <- sig_pathways
  }
}

if (length(all_sig_pathways) > 0) {
  combined_pathways <- bind_rows(all_sig_pathways)
  
  write.csv(combined_pathways, 
            paste0(summary_dir, "00_ALL_SIGNIFICANT_PATHWAYS_COMBINED.csv"), 
            row.names = FALSE)
  
  # Pathway frequency
  pathway_freq <- combined_pathways %>%
    group_by(pathway_name) %>%
    summarise(
      n_chemicals = n(),
      median_fdr = median(adjust.p),
      min_fdr = min(adjust.p),
      max_fdr = max(adjust.p),
      chemicals = paste(unique(chemical), collapse = "; ")
    ) %>%
    arrange(desc(n_chemicals), median_fdr)
  
  write.csv(pathway_freq, 
            paste0(summary_dir, "00_PATHWAY_FREQUENCY_ACROSS_CHEMICALS.csv"), 
            row.names = FALSE)
  
  cat("Most frequently enriched pathways:\n")
  print(head(pathway_freq %>% select(pathway_name, n_chemicals, median_fdr), 15))
  
  # Create frequency plot
  if (nrow(pathway_freq) > 0) {
    top_freq <- pathway_freq %>%
      filter(n_chemicals >= 3) %>%  # Only pathways in 3+ chemicals
      head(30)
    
    if (nrow(top_freq) > 0) {
      p_freq <- ggplot(top_freq, aes(x = reorder(pathway_name, n_chemicals), y = n_chemicals)) +
        geom_col(aes(fill = -log10(median_fdr)), color = "black", size = 0.3) +
        scale_fill_gradient(low = "lightblue", high = "darkred", name = "-log10(Median FDR)") +
        coord_flip() +
        labs(
          title = "Most Frequently Enriched Pathways Across Chemicals",
          subtitle = paste0("Pathways appearing in 3+ chemicals (out of ", nrow(overall_stats), ")"),
          x = "Pathway",
          y = "Number of Chemicals"
        ) +
        theme_minimal(base_size = 11) +
        theme(
          axis.text.y = element_text(size = 9),
          plot.title = element_text(face = "bold")
        )
      
      ggsave(paste0(summary_dir, "00_PATHWAY_FREQUENCY_PLOT.pdf"), p_freq, width = 12, height = 10)
      ggsave(paste0(summary_dir, "00_PATHWAY_FREQUENCY_PLOT.png"), p_freq, width = 12, height = 10, dpi = 300)
    }
  }
}

cat("\n\n========================================\n")
cat("ANALYSIS COMPLETE!\n")
cat("========================================\n")
cat("\nAll results saved to:", summary_dir, "\n")
cat("\nOutput structure:\n")
cat("- Individual chemical folders with:\n")
cat("  * Tier classifications\n")
cat("  * Theme summaries\n")
cat("  * Top 20 for publication\n")
cat("  * Visualization plots\n")
cat("- Overall summary files:\n")
cat("  * 00_OVERALL_STATISTICS.csv\n")
cat("  * 00_ALL_SIGNIFICANT_PATHWAYS_COMBINED.csv\n")
cat("  * 00_PATHWAY_FREQUENCY_ACROSS_CHEMICALS.csv\n")
cat("  * 00_PATHWAY_FREQUENCY_PLOT.pdf/png\n")