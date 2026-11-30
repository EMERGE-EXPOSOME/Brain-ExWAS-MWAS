# ---- Project paths ---------------------------------------------------------
# Run from the repository root, or set BRAIN_EXPOSOMICS_ROOT to the directory
# containing 1_Input_dataset, 2_Output_dataset, 3_Results, 4_WMAS, etc.
project_root <- normalizePath(Sys.getenv("BRAIN_EXPOSOMICS_ROOT", unset = "."),
                              winslash = "/", mustWork = TRUE)
project_path <- function(path) file.path(project_root, path)

library(circlize)
library(ComplexHeatmap)
library(dplyr)
library(readr)
library(grid)

# --- Load data ---
df <- read_csv(project_path("EIC_Annotation/MWAS EIC/Dataset for Circle Heatmap.csv"))

# --- Sort and index ---
df <- df %>%
  arrange(Exposure, ADMarker_Category) %>%
  group_by(Exposure) %>%
  mutate(idx = row_number()) %>%
  ungroup()

# --- Factor with explicit levels to lock order ---
df$Exposure     <- factor(df$Exposure, levels = unique(df$Exposure))
exposure_levels <- levels(df$Exposure)

# --- Color functions ---
exp_lim <- max(abs(df$Exposure_Beta), na.rm = TRUE)
ad_lim  <- max(abs(df$ADMarker_Beta),  na.rm = TRUE)

col_exposure <- colorRamp2(c(-exp_lim, 0, exp_lim), c("#2166ac", "#f7f7f7", "#d6604d"))
col_admarker <- colorRamp2(c(-ad_lim,  0, ad_lim),  c("#2166ac", "#f7f7f7", "#d6604d"))

# --- Colors ---
exposure_colors <- setNames(
  c("#81BD9E","#327AD3", "#FE9616"),
  exposure_levels
)

admarker_levels <- c("ABC", "Braak Stage", "CERAD")
admarker_colors <- setNames(
  c("#B5E3EA", "#F5EFBA", "#C7B8DA"),
  admarker_levels
)

# --- Track heights (tune these to resize the circle) ---
track1_h <- mm_h(10)    # metabolite labels
track2_h <- mm_h(5)    # AD marker band
track3_h <- 0.1       # AD marker beta
track4_h <- 0.1       # exposure beta
track5_h <- mm_h(5)    # exposure band

# ─────────────────────────────────────────────────────────
# PNG
# ─────────────────────────────────────────────────────────
png(
  filename = project_path("EIC_Annotation/MWAS EIC/circular_heatmap_FLAME2.png"),
  width    = 4000,
  height   = 4000,
  res      = 300
)

circos.clear()

gap_after <- rep(3, length(exposure_levels))
gap_after[length(exposure_levels)] <- 10
names(gap_after) <- exposure_levels

circos.par(
  start.degree  = 90,
  clock.wise    = TRUE,
  gap.after     = gap_after,
  track.margin  = c(0.005, 0.005),
  cell.padding  = c(0, 0, 0, 0),
  canvas.xlim   = c(-1.2, 1.2),
  canvas.ylim   = c(-1.2, 1.2)
)

# ── Key fix: initialize with explicit xlim per sector ────
# This ensures every track uses identical x boundaries
sector_xlim <- tapply(df$idx, df$Exposure, function(i) c(0.5, max(i) + 0.5))

circos.initialize(
  factors = df$Exposure,
  xlim    = do.call(rbind, sector_xlim[exposure_levels])
)

# ── Safe row lookup: always sorted by idx ────────────────
get_rows <- function(sector) {
  rows <- which(df$Exposure == sector)
  rows[order(df$idx[rows])]
}

# ─────────────────────────────────────────────────────────
# Track 1: Metabolite labels
# ─────────────────────────────────────────────────────────
circos.track(
  factors      = df$Exposure,
  x            = df$idx,
  ylim         = c(0, 1),
  track.height = track1_h,
  bg.border    = NA,
  bg.col       = NA,
  panel.fun    = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    rows   <- get_rows(sector)
    for (j in seq_along(rows)) {
      circos.text(
        x          = j,           # matches xlim center of each cell
        y          = 0.5,
        labels     = df$Metabolites[rows[j]],
        facing     = "clockwise",
        niceFacing = TRUE,
        cex        = 0.7,
        adj        = c(0, 0.5)
      )
    }
  }
)

# ─────────────────────────────────────────────────────────
# Track 2: AD Marker category band
# ─────────────────────────────────────────────────────────
circos.track(
  factors      = df$Exposure,
  x            = df$idx,
  ylim         = c(0, 1),
  track.height = track2_h,
  bg.border    = NA,
  bg.col       = NA,
  panel.fun    = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    rows   <- get_rows(sector)
    n      <- length(rows)
    xlim   <- get.cell.meta.data("xlim")
    
    for (j in seq_len(n)) {
      cat_j    <- df$ADMarker_Category[rows[j]]
      cat_next <- if (j < n) df$ADMarker_Category[rows[j + 1]] else NA
      circos.rect(
        xleft   = xlim[1] + (j - 1) * diff(xlim) / n,
        ybottom = 0,
        xright  = xlim[1] + j * diff(xlim) / n,
        ytop    = 1,
        col     = admarker_colors[cat_j],
        border  = ifelse(is.na(cat_next) || cat_next != cat_j, "white", NA),
        lwd     = 0.8
      )
    }
    
    # Group labels
    rle_res <- rle(df$ADMarker_Category[rows])
    ends    <- cumsum(rle_res$lengths)
    starts  <- c(1, head(ends, -1) + 1)
    for (k in seq_along(rle_res$values)) {
      mid_frac <- ((starts[k] + ends[k]) / 2 - 0.5) / n
      mid_x    <- xlim[1] + mid_frac * diff(xlim)
      circos.text(
        x          = mid_x,
        y          = 0.5,
        labels     = rle_res$values[k],
        facing     = "bending.inside",
        niceFacing = TRUE,
        cex        = 0.001,
        col        = "white",
        font       = 2,
        adj        = c(0.5, 0.5)
      )
    }
  }
)

# ─────────────────────────────────────────────────────────
# Track 3: AD Marker Beta heatmap
# ─────────────────────────────────────────────────────────
circos.track(
  factors      = df$Exposure,
  x            = df$idx,
  ylim         = c(0, 1),
  track.height = track3_h,
  bg.border    = "grey85",
  bg.col       = "#f9f9f9",
  panel.fun    = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    rows   <- get_rows(sector)
    n      <- length(rows)
    xlim   <- get.cell.meta.data("xlim")
    for (j in seq_len(n)) {
      circos.rect(
        xleft   = xlim[1] + (j - 1) * diff(xlim) / n,
        ybottom = 0,
        xright  = xlim[1] + j * diff(xlim) / n,
        ytop    = 1,
        col     = col_admarker(df$ADMarker_Beta[rows[j]]),
        border  = "white",
        lwd     = 0.4
      )
    }
  }
)

# ─────────────────────────────────────────────────────────
# Track 4: Exposure Beta heatmap
# ─────────────────────────────────────────────────────────
circos.track(
  factors      = df$Exposure,
  x            = df$idx,
  ylim         = c(0, 1),
  track.height = track4_h,
  bg.border    = "grey85",
  bg.col       = "#f9f9f9",
  panel.fun    = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    rows   <- get_rows(sector)
    n      <- length(rows)
    xlim   <- get.cell.meta.data("xlim")
    for (j in seq_len(n)) {
      circos.rect(
        xleft   = xlim[1] + (j - 1) * diff(xlim) / n,
        ybottom = 0,
        xright  = xlim[1] + j * diff(xlim) / n,
        ytop    = 1,
        col     = col_exposure(df$Exposure_Beta[rows[j]]),
        border  = "white",
        lwd     = 0.4
      )
    }
  }
)

# ─────────────────────────────────────────────────────────
# Track 5: Exposure band — drawn same way as other tracks
# ─────────────────────────────────────────────────────────
circos.track(
  factors      = df$Exposure,
  x            = df$idx,
  ylim         = c(0, 1),
  track.height = track5_h,
  bg.border    = NA,
  bg.col       = NA,
  panel.fun    = function(x, y) {
    sector <- get.cell.meta.data("sector.index")
    xlim   <- get.cell.meta.data("xlim")
    # Fill entire sector width using the same xlim all tracks use
    circos.rect(
      xleft   = xlim[1],
      ybottom = 0,
      xright  = xlim[2],
      ytop    = 1,
      col     = adjustcolor(exposure_colors[sector], alpha.f = 0.85),
      border  = NA
    )
    circos.text(
      x          = mean(xlim),
      y          = 0.5,
      labels     = sector,
      facing     = "bending.inside",
      niceFacing = TRUE,
      cex        = 0.75,
      font       = 2,
      col        = "white"
    )
  }
)

# ─────────────────────────────────────────────────────────
# Legends
# ─────────────────────────────────────────────────────────
lgd_exp <- Legend(
  title     = "Exposure Beta",
  col_fun   = col_exposure,
  direction = "horizontal",
  title_gp  = gpar(fontsize = 10, fontface = "bold"),
  labels_gp = gpar(fontsize = 9)
)
lgd_ad <- Legend(
  title     = "AD Marker Beta",
  col_fun   = col_admarker,
  direction = "horizontal",
  title_gp  = gpar(fontsize = 10, fontface = "bold"),
  labels_gp = gpar(fontsize = 9)
)
lgd_adcat <- Legend(
  title     = "AD Marker",
  at        = admarker_levels,
  legend_gp = gpar(fill = admarker_colors[admarker_levels]),
  title_gp  = gpar(fontsize = 10, fontface = "bold"),
  labels_gp = gpar(fontsize = 9)
)
lgd_sector <- Legend(
  title     = "Exposure",
  at        = exposure_levels,
  legend_gp = gpar(fill = exposure_colors[exposure_levels]),
  title_gp  = gpar(fontsize = 10, fontface = "bold"),
  labels_gp = gpar(fontsize = 9)
)

draw(
  packLegend(lgd_exp, lgd_ad, lgd_adcat, lgd_sector,
             direction = "vertical", gap = unit(3, "mm")),
  x    = unit(0.5, "npc"),
  y    = unit(0.5, "npc"),
  just = c("center", "center")
)

circos.clear()
dev.off()

cat("Saved to circular_heatmap_FLAME2.png\n")