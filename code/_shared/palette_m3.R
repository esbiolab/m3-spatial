# =============================================================================
# palette_m3.R - colours shared by all figures, one rule per role
#   source(file.path(Sys.getenv("M3_ROOT"), "code/_shared/palette_m3.R"))
# =============================================================================

# -- direction of an effect (up / down, higher / lower, HR > 1 / < 1) --------
PAL_UP         <- "#B2182B"   # RdBu 11-class end
PAL_DOWN       <- "#2166AC"
PAL_UP_LIGHT   <- "#D6604D"   # per-specimen points behind a pooled estimate
PAL_DOWN_LIGHT <- "#4393C3"
PAL_NS_FILL    <- "white"     # non-significant estimate: open circle
PAL_NS_EDGE    <- "#6E6E6E"
PAL_REF_LINE   <- "#9E9E9E"   # zero / reference lines
# diverging heatmaps: RdBu through white
PAL_DIVERGING  <- c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7",
                    "#FDDBC7", "#F4A582", "#D6604D", "#B2182B")
# sequential (one sign only: ARI, agreement, density)
PAL_SEQ_BLUE   <- c("#F7F7F7", "#D1E5F0", "#92C5DE", "#4393C3", "#2166AC")

# -- malignancy: cancer = purple, non-malignant epithelium = gold -----------
PAL_MALIGNANT       <- "#7A5195"   # malignant cells / epithelium points
PAL_MALIGNANT_LIGHT <- "#C9B3DA"   # malignant region fill, light context
PAL_MALIGNANT_DARK  <- "#4B2C82"   # tumor core niche, malignant-adjacent stroma
PAL_NONMALIGNANT       <- "#E3C454"
PAL_NONMALIGNANT_DARK  <- "#A88A2A"  # nonmalignant-adjacent stroma
PAL_GRADE <- c(Benign = "#E3C454", `Mild atypia` = "#C9B3DA",
               Adenoma = "#8E6BB0", Carcinoma = "#4B2C82")   # ordinal

# -- neutrals ---------------------------------------------------------------
PAL_OTHER      <- "#D9D9D9"   # 'other cells' in spatial maps
PAL_NEUTRAL    <- "#BDBDBD"   # reference group drawn without emphasis
PAL_NEUTRAL_DK <- "#4E5D69"   # dark slate for boxes, lines, labels
PAL_BAND       <- c("#F4F4F4", "#EAEAEA")   # alternating background bands

# -- two-condition contrasts -------------------------------------------------
PAL_N0 <- "#92C5DE"; PAL_NPLUS <- "#B2182B"            # lymph node status
PAL_IMMUNE_POLE <- "#2B7BB9"; PAL_DESMO_POLE <- "#B3618F"  # Figure 4 balance axis
PAL_FORMAT <- c(TMA = "#5B7083", `Non-TMA` = "#C9A66B")   # tissue format

# -- cancer types -------------------------------------------------------------
PAL_CANCER <- c(HNSCC = "#252B5B", ESCA = "#795998", STAD = "#2A6FAE",
  HCC = "#B5C5D5", PDAC = "#80CCDF", CRC = "#B1342D", RCC = "#E2A33E",
  BLCA = "#F2BC9F", UTUC = "#E0CB4A", PRAD = "#BFCD70", BRCA = "#E69EA6",
  UCEC = "#D25A8E", CESC = "#72BD95", OV = "#2E9C8A", Other = "#BDBDBD")

# -- cohort / workflow (Figure 1) ----------------------------------------------
PAL_COHORT <- c(A = "#3F8F7F", B1 = "#B8694A", B2 = "#D59A7C", B3 = "#EBC9B4")
PAL_POINT  <- c(Registration = "#7D8E9B", Surgery = "#4E5D69", `Other timepoint` = "#B9C3CA")
PAL_PHASE  <- c(Preparation = "#466A86", Run = "#8EA8BC", Annotation = "#D2DCE4")

# -- cell types that appear in more than one figure (same colour everywhere)
PAL_CELL <- c(myCAF_ACTA2 = "#B2182B", iCAF_IL6 = "#F4A582", Mph_SPP1 = "#E08214",
  Mph_NLRP3 = "#3A3A3A", Mph_CXCL10 = "#1B7837", CD4T_IFNstim = "#762A83",
  Fb_TCF21 = "#1D3557", B_GCB = "#E06A2C", B_Plasma = "#5FBFAE",
  B_Naive = "#1F3A7A", B_Memory = "#7EA7D3", `CD4T, CD8T` = "#EBC85A",
  Stromal = "#8DBF8B")
PAL_HIGHLIGHT <- "#CF4A8B"    # germinal centre outline
