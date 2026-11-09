
library(dplyr)
library(stringr)
library(MASS)
library(ggplot2)

results_combined <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE/APOE_c18_hilic_combined.csv")
out_dir <- "C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE"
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
outcome_to_plot <- "Braak_Stage"  # Change to CERAD, "ABC" or "Braak_Stage"
show_significant_only <- FALSE
limit_per_group <- FALSE
top_n_per_group <- 10

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot)%>%
  filter(group_number == "2")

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
  
  output_file <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, "_Group2.png"))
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
  
  output_compact <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, "_compact_Group2.jpg"))
  ggsave(output_compact, plot = p2,
         width = 5,
         height = max(3, nrow(plot_data_filtered)/2 * 0.25),
         dpi = 300,
         limitsize = FALSE)
  
  message("\n========== Compact forest plot saved to: ==========")
  message(output_compact)
  
} else {
  message("\nWARNING: No data available for forest plot")
}

message("\n========== APOE-stratified analysis complete! ==========")





##consistent order###
library(dplyr)
library(stringr)
library(MASS)
library(ggplot2)

results_combined <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE/APOE_c18_hilic_combined.csv")
out_dir <- "C:/Working/ADRD/Exogeous/5_development/3_Results/4_Strat_APOE"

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
outcome_to_plot <- "CERAD"  # Change to CERAD, "ABC" or "Braak_Stage"
show_significant_only <- FALSE
limit_per_group <- FALSE
top_n_per_group <- 10

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot) %>%
  filter(group_number == "2")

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
                           feature)
  )

## ---- Prepare data for plotting ----
plot_data_final <- plot_data_filtered %>%
  mutate(
    group_number = as.numeric(group_number),
    significant = ifelse(p.value < 0.05, "Yes", "No")
  ) %>%
  arrange(group_number, platform, APOE_stratum, desc(p.value))

# Custom feature order (top to bottom in plot)
custom_order <- c(
  "Vitamin A",
  "Linolenic Acid",
  "Choline",
  "Eicosapentaenoic Acid"
)

# Any features not in custom_order are appended alphabetically at the bottom
remaining <- plot_data_final %>%
  filter(!feature_label %in% custom_order) %>%
  distinct(feature_label) %>%
  arrange(feature_label) %>%
  pull(feature_label)

feature_order <- c(custom_order, remaining)

# Retain only levels that actually appear in the data
feature_order <- feature_order[feature_order %in% plot_data_final$feature_label]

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
  
  output_file <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, "_Group2.png"))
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
  
  output_compact <- file.path(out_dir, paste0("Forest_Plot_APOE_Combined_", outcome_to_plot, "_compact_Group2.jpg"))
  ggsave(output_compact, plot = p2,
         width = 5,
         height = max(3, nrow(plot_data_filtered)/2 * 0.25),
         dpi = 300,
         limitsize = FALSE)
  
  message("\n========== Compact forest plot saved to: ==========")
  message(output_compact)
  
} else {
  message("\nWARNING: No data available for forest plot")
}

message("\n========== APOE-stratified analysis complete! ==========")