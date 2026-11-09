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
outcome_to_plot <- "Braak_Stage"  # Change to "CERAD", "ABC" or "Braak_Stage" as needed
show_significant_only <- FALSE  # TRUE = only p < 0.05
limit_per_group <- FALSE         # Limit features per group
top_n_per_group <- 10           # Top N features per group

## ---- Filter data ----
plot_data_filtered <- results_plot %>%
  filter(marker == outcome_to_plot)%>%
  filter(group_number == "2")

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
output_file <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, "_Group2.png"))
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
output_compact <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, "_compact_Group2.jpg"))
ggsave(output_compact, plot = p2,
       width = 5,
       height = max(3, nrow(plot_data_filtered)/2 * 0.25),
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







##consistent order##
## ===== Forest Plot for Sex-Stratified Results =====
library(ggplot2)
library(dplyr)

## ---- Setup for Forest Plot ----
map_path_c18 <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_c18.csv"
map_path_hilic <- "C:/Working/ADRD/Exogeous/5_development/1_Input_dataset/3_Strat_Sex/Chemical_Feature_Mapping_hilic.csv"

map_c18 <- read.csv(map_path_c18)
map_hilic <- read.csv(map_path_hilic)

map_combined <- bind_rows(
  map_c18 %>% mutate(platform = "c18"),
  map_hilic %>% mutate(platform = "hilic")
) %>%
  dplyr::select(Final_Feature_ID, CNAME, chemical_group = Group) %>%
  distinct()

## ---- Load results from both platforms ----
results_c18 <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_c18_notimputed.csv")
results_hilic <- read.csv("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/Sex_hilic_notimputed.csv")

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

results_plot <- results_plot %>%
  mutate(
    group_number = as.character(chemical_group),
    chemical_group_label = ifelse(as.character(chemical_group) %in% names(group_names),
                                  group_names[as.character(chemical_group)],
                                  paste0("Group", chemical_group))
  )

## ---- Filter options ----
outcome_to_plot <- "ABC"  # Change to "CERAD", "ABC" or "Braak_Stage" as needed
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
  arrange(group_number, sex_stratum, desc(p.value)) %>%
  mutate(feature_id = paste0(feature_label, "_", group_number))

# Custom feature order (top to bottom in plot)
custom_order <- c(
  "Vitamin A",
  "Linolenic Acid",
  "Choline",
  "Eicosapentaenoic Acid"
)

# Remaining features appended alphabetically
remaining <- plot_data_final %>%
  filter(!feature_label %in% custom_order) %>%
  distinct(feature_label) %>%
  arrange(feature_label) %>%
  pull(feature_label)

feature_order_labels <- c(custom_order, remaining)
feature_order_labels <- feature_order_labels[feature_order_labels %in% plot_data_final$feature_label]

# Map to feature_id for factor ordering
feature_order <- plot_data_final %>%
  distinct(feature_label, feature_id, group_number) %>%
  mutate(feature_label = factor(feature_label, levels = feature_order_labels)) %>%
  arrange(feature_label) %>%
  pull(feature_id)

plot_data_final <- plot_data_final %>%
  mutate(feature_id = factor(feature_id, levels = feature_order))

## ===== Create Forest Plot =====
output_dir <- paste0("C:/Working/ADRD/Exogeous/5_development/3_Results/3_Strat_Sex/", outcome_to_plot)
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

p1 <- ggplot(plot_data_final, aes(x = OR, y = feature_id, color = sex_stratum)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.7) +
  
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high),
                 height = 0.3,
                 linewidth = 0.6,
                 position = position_dodge(width = 0.6)) +
  
  geom_point(aes(shape = sex_stratum),
             size = 3,
             position = position_dodge(width = 0.6)) +
  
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
  
  scale_y_discrete(labels = setNames(plot_data_final$feature_label,
                                     plot_data_final$feature_id)) +
  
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

output_file <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, "_Group2.png"))
ggsave(output_file, plot = p1,
       width = 10,
       height = max(10, nrow(plot_data_filtered)/2 * 0.3),
       limitsize = FALSE)

message("\n========== Forest plot saved to: ==========")
message(output_file)

## ===== Compact Version =====
p2 <- ggplot(plot_data_final, aes(x = OR, y = feature_id, color = sex_stratum)) +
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
  scale_y_discrete(labels = setNames(plot_data_final$feature_label,
                                     plot_data_final$feature_id)) +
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

output_compact <- file.path(output_dir, paste0("Forest_Plot_Sex_Stratified_", outcome_to_plot, "_compact_Group2.jpg"))
ggsave(output_compact, plot = p2,
       width = 5,
       height = max(3, nrow(plot_data_filtered)/2 * 0.25),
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