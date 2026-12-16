# =============================================================================
# Shared configuration for the Figure 4-6 and Supplementary Figure S4-S6
# drawing scripts (R side): niche and cell-type palettes, label helper, theme
#   sources : code/_shared/stat_format.R
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales); library(reshape2)
  library(ggtext)
})

source(file.path(Sys.getenv("M3_ROOT"), "code/_shared/stat_format.R"))

M3 <- Sys.getenv("M3_ROOT")

# ---- palette ----------------------------------------------------------------
NICHE_COL <- c(
  Core_Hyp           = "#8E2F3A",
  Core_CC            = "#D9A441",
  Core_MYC           = "#C4622D",
  Core_EMT           = "#4A7B94",
  Core_IFN           = "#7FA05A",
  Tumor_core         = "#4B2C82",
  Tumor_vascular     = "#D1741E",
  Desmoplastic       = "#B3618F",
  Tumor_immune       = "#2B7BB9",
  Fibrotic_stroma    = "#79B3CB",
  Normal_stroma      = "#4DBBBE",
  Lymphoid_aggregate = "#2E9E7C",
  Normal_epithelium  = "#BCB26F",
  unassigned         = "#E8E8E8"
)

# Cell-type colours shared with Figures 2 and 3
CELLTYPE_COL <- c(
  Epithelial   = "#7A5195",
  Stromal      = "#B5D99C",
  Endothelial  = "#F8CD9CFF",
  Myeloid      = "#F6A1A5FF",
  CD8T         = "#1BB6AFFF",
  CD4T         = "#2B7BB9",
  B            = "#1F3A7A",
  Other        = "#C8C8C8"
)

nice <- function(x) gsub("_", " ", x)

# ---- theme ------------------------------------------------------------------
theme_fig4 <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text         = element_text(size = base_size - 1, colour = "black"),
      axis.title        = element_text(size = base_size, colour = "black"),
      axis.line         = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks        = element_line(linewidth = 0.3, colour = "black"),
      legend.title      = element_text(size = base_size - 1.2),
      legend.text       = ggtext::element_markdown(size = base_size - 1.4),
      plot.caption      = ggtext::element_markdown(size = base_size - 1.6,
                                                   colour = "grey35", hjust = 0),
      legend.key.size   = unit(3, "mm"),
      legend.background = element_blank(),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      plot.margin       = margin(2, 2, 2, 2)
    )
}
