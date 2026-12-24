# ============================================================
# 00-figure-helpers.R
# Shared utilities for manuscript figure generation
# ============================================================

# ============================================================
# 1. DIRECTORY CONFIGURATION
# ============================================================

# Each panel supplies its project root and panel identifier before sourcing.
if (!exists("project_root", inherits = FALSE) || !exists("panel_id", inherits = FALSE)) {
  stop("Run a panel script, or define project_root and panel_id before sourcing this helper.")
}
root_dir <- normalizePath(project_root, mustWork = TRUE)
fg_dir <- file.path(root_dir, "analyses", "fgsea", "results")
de_dir <- file.path(root_dir, "analyses", "de-analysis", "results")
panel_dir <- file.path(root_dir, "analyses", "manuscript-figures", panel_id)
plot_dir <- file.path(panel_dir, "plots")
results_dir <- file.path(panel_dir, "results")
# Retain the original variable name for compatibility with existing analysis code.
out <- results_dir
for (directory in c(plot_dir, results_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# Shared I/O is available even for panels that do not use fgsea.
# Preserve each caller's PDF device, dimensions, background and size limits.
save_pdf <- function(filename, plot, ...) {
  ggplot2::ggsave(filename = filename, plot = plot, ...)
}

# Store the original plotting table separately from the PDF.
write_panel_data <- function(dat, id) {
  if (!is.null(dat)) {
    readr::write_csv(dat, file.path(results_dir, paste0(id, "_data.csv")))
  }
  invisible(dat)
}

save_panel <- function(p, id, dat = NULL, w = 9, h = 5) {
  save_pdf(file.path(plot_dir, paste0(id, ".pdf")), p,
           width = w, height = h, units = "in", limitsize = FALSE)
  write_panel_data(dat, id)
  message("Saved ", id)
  invisible(p)
}

# Preserve interactive previews; avoid creating an unintended Rplots.pdf in batch runs.
preview_plot <- function(p) {
  if (interactive()) print(p)
  invisible(p)
}

# Explicit white-background PDF exports, retaining the original size limit.
save_white_pdf <- function(p, id, w, h, limitsize = TRUE, directory = plot_dir) {
  save_pdf(file.path(directory, paste0(id, ".pdf")), p,
           device = "pdf", width = w, height = h, units = "in",
           bg = "white", limitsize = limitsize)
}

# Export the exact plotted data alongside a white-background vector figure.
export_white_panel <- function(p, id, dat, w, h, limitsize = FALSE) {
  save_white_pdf(p, id, w, h, limitsize = limitsize)
  write_panel_data(dat, id)
  invisible(p)
}

# Figure 5D reads only precomputed cell fractions; do not load enrichment data.
if (!identical(panel_id, "Fig5D")) {
# Enrichment initialization and legacy plotting functions share the panel environment.
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})

# ============================================================
# 2. ANALYSIS PARAMETERS
# ============================================================

# Change to padj_all_GMT or padj_global for sensitivity
FDR_COLUMN <- "padj_module"

FDR <- 0.25

# Reproduce original; use 10 or 15 for sensitivity
MIN_MATCHED <- 1L

set.seed(42)

# ============================================================
# 3. LOAD AND VALIDATE FGSEA RESULTS
# ============================================================

input <- file.path(
  fg_dir,
  "ALL_fgsea_merged_results.csv"
)

if (!file.exists(input)) {
  stop("Missing: ", input)
}

raw <- readr::read_csv(
  input,
  show_col_types = FALSE
)

req <- c(
  "Dataset",
  "Species",
  "Model",
  "Comparison",
  "Numerator",
  "Denominator",
  "Contrast_type",
  "Module",
  "pathway",
  "NES",
  "pval",
  "leadingEdge",
  FDR_COLUMN
)

if (length(setdiff(req, names(raw)))) {
  stop(
    "Missing columns: ",
    paste(setdiff(req, names(raw)), collapse = ", ")
  )
}

if (anyDuplicated(raw[c("Comparison", "pathway")])) {
  stop(
    "Duplicate comparison/pathway rows; resolve in merged CSV first."
  )
}

if (!"Pathway_label" %in% names(raw)) {
  raw$Pathway_label <- raw$pathway
}

if (!"Matched_size" %in% names(raw)) {
  raw$Matched_size <- raw$size
}

stopifnot(
  is.numeric(raw$Matched_size),
  is.numeric(raw[[FDR_COLUMN]])
)

# ============================================================
# 4. PATHWAY AND GROUP LABEL UTILITIES
# ============================================================

canon <- function(x) {

  x <- stringr::str_squish(x)

  x <- sub(
    "^Signaling pathways: Iron/Heme related Pathways: ",
    "",
    x
  )

  x <- str_replace_all(
    x,
    c(
      "Survivial" = "Survival",
      "Coq" = "CoQ",
      "Panapoptosis" = "PANoptosis",
      "Regulation Of" = "Regulation of"
    )
  )

  x <- sub(
    "^Cyto-Ribosome:$",
    "Cyto-Ribosome",
    x
  )

  tolower(x)
}

short_group <- function(x) {
  gsub("_", " ", x, fixed = TRUE)
}

# ============================================================
# 5. COMPARISON METADATA
# ============================================================

meta <- raw %>%
  dplyr::distinct(
    Dataset,
    Species,
    Model,
    Comparison,
    Numerator,
    Denominator,
    Contrast_type
  ) %>%
  dplyr::mutate(
    Time = as.numeric(
      str_match(Numerator, "_([0-9.]+)h$")[, 2]
    ),
    Drug = sub("_.*$", "", Numerator),
    Unmatched =
      Contrast_type == "Treatment_vs_control_unmatched_time",
    Label = paste0(
      short_group(Numerator),
      " vs ",
      short_group(Denominator),
      dplyr::if_else(Unmatched, " *", "")
    ),
    Full_label = paste(
      Model,
      Label,
      sep = " | "
    )
  ) %>%
  dplyr::arrange(
    Species,
    Model,
    Contrast_type,
    Drug,
    Time,
    Numerator,
    Denominator
  )

stopifnot(!anyDuplicated(meta$Comparison))

if (nrow(meta) != 50) {
  warning(
    "Expected 50 comparisons; found ",
    nrow(meta)
  )
}

# ============================================================
# 6. PREPARE FGSEA DATA
# ============================================================

d <- raw %>%
  dplyr::mutate(
    Key = canon(Pathway_label),
    Q = .data[[FDR_COLUMN]]
  ) %>%
  dplyr::left_join(
    dplyr::select(
      meta,
      Comparison,
      Time,
      Drug,
      Unmatched,
      Label,
      Full_label
    ),
    by = "Comparison"
  ) %>%
  dplyr::filter(
    is.finite(NES),
    is.finite(Q),
    Matched_size >= MIN_MATCHED
  ) %>%
  dplyr::mutate(
    Mark = dplyr::case_when(
      Q < 0.05 ~ "**",
      Q < FDR  ~ "*",
      TRUE     ~ ""
    ),
    Sig = Q < FDR
  )

if (anyDuplicated(d[c("Comparison", "Key")])) {
  stop(
    "Canonical pathway collision; inspect labels."
  )
}

if (!nrow(d)) {
  stop("No eligible pathways")
}

# Save comparison and pathway inventories

readr::write_csv(
  meta,
  file.path(out, "comparison_inventory.csv")
)

readr::write_csv(
  dplyr::distinct(
    d,
    Species,
    Module,
    pathway,
    Pathway_label,
    Key
  ),
  file.path(out, "pathway_inventory.csv")
)

# Shared figure caption

cap <- paste0(
  "FDR: ", FDR_COLUMN,
  "; * < ", FDR,
  "; ** < 0.05",
  "; minimum matched genes = ", MIN_MATCHED,
  ". * in comparison label = unmatched control time."
)

# Global observed NES limits (the original resistance-specific lim is defined below).
NES_MIN_GLOBAL <- min(d$NES, na.rm = TRUE)
NES_MAX_GLOBAL <- max(d$NES, na.rm = TRUE)

NES_LIMITS_GLOBAL <- c(
  NES_MIN_GLOBAL,
  NES_MAX_GLOBAL
)

# ============================================================
# 7. PUBLICATION-READY COLORS AND THEME
# ============================================================

# ------------------------------------------------------------
# Species-specific colors
# ------------------------------------------------------------

human_color <- "#3C5488"
mouse_color <- "#D55E00"

species_colors <- c(
  "Human" = human_color,
  "Mouse" = mouse_color
)

# ------------------------------------------------------------
# NES gradient colors
# ------------------------------------------------------------

#blue <- "#315A9A"
#red  <- "#B9363E"
#grey <- "#9CA3AF"

teal <- "#287D8E"
white <- "white"
purple <- "#AA4499"

# ------------------------------------------------------------
# Global font size settings
# ------------------------------------------------------------

FONT_BASE         <- 14
FONT_AXIS_X       <- 12
FONT_AXIS_Y       <- 12
FONT_AXIS_TITLE   <- 14
FONT_STRIP        <- 14
FONT_LEGEND       <- 12
FONT_LEGEND_TITLE <- 13
FONT_CAPTION      <- 10

# ------------------------------------------------------------
# Publication-ready theme
# ------------------------------------------------------------

base_theme <- theme_bw(base_size = FONT_BASE) +
  theme(

    # Remove figure heading and subtitle
    plot.title = element_blank(),
    plot.subtitle = element_blank(),

    # Remove gridlines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),

    # X-axis tick labels
    axis.text.x = element_text(
      size = FONT_AXIS_X,
      colour = "black"
    ),

    # Y-axis tick labels
    axis.text.y = element_text(
      size = FONT_AXIS_Y,
      colour = "black"
    ),

    # X-axis title
    axis.title.x = element_text(
      size = FONT_AXIS_TITLE,
      face = "bold",
      colour = "black",
      margin = margin(t = 8)
    ),

    # Y-axis title
    axis.title.y = element_text(
      size = FONT_AXIS_TITLE,
      face = "bold",
      colour = "black",
      margin = margin(r = 8)
    ),

    # Grey facet panel background
    strip.background = element_rect(
      fill = "#F0F0F0",
      colour = "black",
      linewidth = 0.5
    ),

    # Facet panel headings
    strip.text = element_text(
      size = FONT_STRIP,
      face = "bold",
      colour = "black",
      margin = margin(t = 6, b = 6)
    ),

    # Panel borders
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),

    # Panel spacing
    panel.spacing.x = grid::unit(1.2, "cm"),
    panel.spacing.y = grid::unit(0.6, "cm"),

    # Legend position
    legend.position = "bottom",

    # Legend labels
    legend.text = element_text(
      size = FONT_LEGEND,
      colour = "black"
    ),

    # Legend title
    legend.title = element_text(
      size = FONT_LEGEND_TITLE,
      face = "bold"
    ),
    legend.key.size = grid::unit(0.5, "cm"),

    # Figure caption
    plot.caption = element_text(
      hjust = 0,
      size = FONT_CAPTION
    ),

    # Outer margins
    plot.margin = margin(10, 15, 10, 10)
  )

# ============================================================
# 8. FIGURE EXPORT UTILITIES
# ============================================================

# Spearman correlation with the original finite-pair and variability checks.
safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(NA_real_)
  }
  stats::cor(x, y, method = "spearman")
}

# ------------------------------------------------------------
# Skipped panel logging
# ------------------------------------------------------------

skip <- function(id, reason) {

  message(
    "SKIP ", id, ": ", reason
  )

  cat(
    id, ": ", reason, "\n",
    file = file.path(out, "skipped_panels.txt"),
    append = TRUE
  )

  invisible(NULL)
}

# ============================================================
# 9. PATHWAY SELECTION UTILITIES
# ============================================================

keys <- function(...) {
  canon(c(...))
}

pick <- function(dat, paths) {

  dplyr::filter(
    dat,
    Key %in% canon(paths)
  )
}

# Representative sets fixed before plotting,
# not chosen by observed NES.

# ------------------------------------------------------------
# Mitochondrial and translational pathways
# ------------------------------------------------------------

mitra <- c(
  "OXPHOS",
  "OXPHOS: MT-Ribosome",
  "Cyto-Ribosome: Biogenesis",
  "Cytosolic Protein Import"
)

# ------------------------------------------------------------
# ER proteostasis
# ------------------------------------------------------------

er <- "UPR MT/ER: Target-Gene: UPR ER"

# ------------------------------------------------------------
# Cellular stress pathways
# ------------------------------------------------------------

stress <- c(
  "ISR",
  "ISR: Target-Gene",
  "UPR MT/ER: Sensor/Initiator: UPR MT",
  "UPR MT/ER: Target-Gene: UPR MT",
  "UPR MT/ER: Sensor/Initiator: UPR ER",
  er,
  "Mitophagy",
  "Antioxidant Defenses",
  "mTOR",
  "HIF"
)

# ------------------------------------------------------------
# OXPHOS complexes
# ------------------------------------------------------------

complexes <- paste(
  "OXPHOS: Complex",
  c("I", "II", "III", "IV", "V"),
  sep = " "
)

# ------------------------------------------------------------
# Mitochondrial biogenesis
# ------------------------------------------------------------

biogenesis <- c(
  "OXPHOS: MT-Biogenesis",
  "OXPHOS: MT-Biogenesis: mtDNA replication",
  "OXPHOS: MT-Biogenesis: mtDNA transcription",
  "OXPHOS: MT-Biogenesis: nDNA transcription"
)

# ------------------------------------------------------------
# Metabolic pathways
# ------------------------------------------------------------

metabolism <- c(
  "Metabolism: Glycolysis",
  "Metabolism: TCA Cycle",
  "Metabolism: Fatty Acid Oxidation",
  "Metabolism: Fatty Acid Synthesis",
  "Metabolism: NADPH Synthesis-pentose Phosphate Cycle",
  "Metabolism: Nucleotide Synthesis",
  "Metabolism: Folate Single Carbon Metabolism"
)

# ------------------------------------------------------------
# Immune and inflammatory pathways
# ------------------------------------------------------------

immune <- c(
  "Innate Immune",
  "Innate Immune: Inflammation",
  "Innate Immune: Antigen Presentation",
  "Adaptive Immune",
  "Adaptive Immune: Antigen Presentation",
  "Adaptive Immune: Cytokines",
  "mtDNA/dsRNA Innate Immune",
  "mtDNA/dsRNA Innate Immune: cGAS-STING",
  "mtDNA/dsRNA Innate Immune: Inflammasome",
  "mtDNA/dsRNA Innate Immune: ZBP1",
  "Extracellular Matrix"
)

# ============================================================
# 10. DATA SUBSETS
# ============================================================

human <- dplyr::filter(
  d,
  Species == "Human"
)

mouse <- dplyr::filter(
  d,
  Species == "Mouse"
)

hresp <- dplyr::filter(
  human,
  grepl("^Treatment_vs_control", Contrast_type)
)

mresp <- dplyr::filter(
  mouse,
  Denominator == "Vehicle",
  Numerator %in% c(
    "TAK",
    "TDM1",
    "Combo",
    "Resistance"
  )
)

resist <- dplyr::filter(
  mouse,
  Numerator == "Resistance",
  Denominator == "TAK"
)

combo <- dplyr::filter(
  mouse,
  Numerator == "Combo",
  Denominator %in% c("TAK", "TDM1")
)

# ============================================================
# 11. FGSEA HEATMAP FUNCTION
# ============================================================

heat <- function(
    dat,
    id,
    title,
    paths = NULL,
    w = NULL,
    h = NULL
) {

  if (!is.null(paths)) {

    dat <- pick(dat, paths)

    order <- canon(paths)
  } else {

    order <- unique(dat$Key)
  }

  if (!nrow(dat)) {
    return(skip(id, "no eligible rows"))
  }

  # Define pathway labels

  labels <- dat %>%
    dplyr::distinct(
      Key,
      Pathway_label
    ) %>%
    dplyr::group_by(Key) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup()

  # Define comparison ordering

  xx <- meta$Comparison[
    meta$Comparison %in% dat$Comparison
  ]

  xl <- setNames(
    meta$Label,
    meta$Comparison
  )

  dat <- dat %>%
    dplyr::mutate(
      X = factor(
        Comparison,
        levels = xx
      ),
      Y = factor(
        Key,
        levels = rev(unique(order))
      )
    )

  # Generate heatmap

  p <- ggplot(
    dat,
    aes(
      x = X,
      y = Y,
      fill = NES
    )
  ) +
    geom_tile(
      colour = "grey88",
      linewidth = 0.2
    ) +
    geom_text(
      aes(label = Mark),
      size = 3.5
    ) +
    scale_fill_gradient2(
      low = teal,
      mid = "white",
      high = purple,
      limits = NES_LIMITS_GLOBAL,
      name = "NES"
    ) +
    scale_y_discrete(
      labels = setNames(
        labels$Pathway_label,
        labels$Key
      )
    ) +
    scale_x_discrete(
      labels = xl
    ) +
    facet_grid(
      . ~ Model,
      scales = "free_x",
      space = "free_x"
    ) +
    base_theme +
    theme(
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = FONT_AXIS_X,
        colour = "black"
      ),
      axis.text.y = element_text(
        size = FONT_AXIS_Y,
        colour = "black"
      ),
      strip.text = element_text(
        size = FONT_STRIP,
        face = "bold",
        colour = "black"
      )
    ) +
    labs(
      title = NULL,
      subtitle = NULL,
      x = NULL,
      y = NULL,
      caption = paste(
        cap,
        "Blank = unavailable, not zero."
      )
    )

  # Export figure
  # Increased automatic dimensions to accommodate larger fonts.

  save_panel(
    p,
    id,
    dat,
    w = if (is.null(w)) {
      max(8, 5 + 0.50 * length(xx))
    } else {
      w
    },
    h = if (is.null(h)) {
      max(
        4.5,
        3.5 + 0.30 * dplyr::n_distinct(dat$Key)
      )
    } else {
      h
    }
  )
}

# ============================================================
# 12. FGSEA LOLLIPOP PLOT FUNCTION
# ============================================================

lim <- ceiling(max(abs(resist$NES), na.rm = TRUE))

lollipop <- function(
    dat,
    id,
    title,
    paths = NULL,
    n = 20
) {

  if (!is.null(paths)) {

    dat <- pick(dat, paths)
  } else {

    dat <- dat %>%
      dplyr::arrange(
        dplyr::desc(abs(NES))
      ) %>%
      dplyr::slice_head(n = n)
  }

  if (!nrow(dat)) {
    return(skip(id, "no eligible rows"))
  }

  if (dplyr::n_distinct(dat$Comparison) != 1) {
    stop("lollipop expects one comparison")
  }

  # Generate lollipop plot

  p <- ggplot(
    dat,
    aes(
      x = NES,
      y = reorder(Pathway_label, NES),
      colour = NES
    )
  ) +
    geom_vline(
      xintercept = 0,
      colour = "grey70",
      linewidth = 0.5
    ) +
    geom_segment(
      aes(
        x = 0,
        xend = NES,
        yend = reorder(Pathway_label, NES),
        linetype = Sig
      ),
      linewidth = 0.7
    ) +
    geom_point(
      aes(shape = Sig),
      size = 3
    ) +
    scale_colour_gradient2(
      low = teal,
      mid = "grey75",
      high = purple,
      limits = NES_LIMITS_GLOBAL
    ) +
    scale_shape_manual(
      values = c(
        "TRUE" = 16,
        "FALSE" = 1
      )
    ) +
    scale_linetype_manual(
      values = c(
        "TRUE" = "solid",
        "FALSE" = "dashed"
      )
    ) +
    base_theme +
    labs(
      title = NULL,
      subtitle = NULL,
      x = "NES",
      y = NULL,
      caption = cap
    ) +
    coord_cartesian(
      xlim = c(-lim, lim)
    )

  save_panel(
    p,
    id,
    dat,
    w = 9,
    h = max(4, 2.5 + 0.35 * nrow(dat))
  )
}

# ============================================================
# 13. RANKED GENE DATA UTILITIES
# ============================================================

read_rank <- function(comp) {

  f <- file.path(
    fg_dir,
    "ranked_genes",
    paste0(comp, "_ranks.csv")
  )

  if (!file.exists(f)) {
    stop("Missing rank file: ", f)
  }

  x <- readr::read_csv(
    f,
    show_col_types = FALSE
  ) %>%
    dplyr::filter(
      !is.na(Gene),
      nzchar(Gene),
      is.finite(stat)
    )

  stopifnot(
    !anyDuplicated(toupper(x$Gene))
  )

  x
}

# ============================================================
# 14. LEADING-EDGE GENE UTILITIES
# ============================================================

lead <- function(dat) {

  dat %>%
    dplyr::select(
      Comparison,
      Species,
      Model,
      Key,
      Pathway_label,
      NES,
      Q,
      leadingEdge
    ) %>%
    tidyr::separate_rows(
      leadingEdge,
      sep = ";\\s*"
    ) %>%
    dplyr::mutate(
      Gene = trimws(leadingEdge)
    ) %>%
    dplyr::filter(
      !is.na(Gene),
      nzchar(Gene)
    ) %>%
    dplyr::distinct(
      Comparison,
      Key,
      Gene,
      .keep_all = TRUE
    )
}

# ============================================================
# 15. LEADING-EDGE RANK HEATMAP
# ============================================================

leading_rank_heat <- function(
    dat,
    id,
    title,
    n = 30
) {

  le <- lead(
    dat %>%
      dplyr::filter(Sig)
  )

  if (!nrow(le)) {
    return(skip(id, "no significant leading edges"))
  }

  # Select by frequency, then alphabetically.
  # Per-species panels only.

  for (sp in unique(le$Species)) {

    sub <- dplyr::filter(
      le,
      Species == sp
    )

    top <- sub %>%
      dplyr::distinct(
        Comparison,
        Gene
      ) %>%
      dplyr::count(
        Gene,
        sort = TRUE
      ) %>%
      dplyr::arrange(
        dplyr::desc(n),
        Gene
      ) %>%
      dplyr::slice_head(n = n)

    comps <- unique(sub$Comparison)

    z <- tryCatch(
      purrr::map_dfr(
        comps,
        function(cc) {

          read_rank(cc) %>%
            dplyr::filter(
              toupper(Gene) %in% toupper(top$Gene)
            ) %>%
            dplyr::mutate(
              Comparison = cc
            )
        }
      ),
      error = function(e) {

        skip(
          id,
          conditionMessage(e)
        )

        NULL
      }
    )

    if (is.null(z) || !nrow(z)) {
      next
    }

    z <- dplyr::left_join(
      z,
      dplyr::select(
        meta,
        Comparison,
        Full_label
      ),
      by = "Comparison"
    )

    bound <- max(abs(z$stat))

    if (!is.finite(bound) || bound == 0) {
      bound <- 1
    }

    # Generate leading-edge heatmap

    p <- ggplot(
      z,
      aes(
        x = Full_label,
        y = Gene,
        fill = stat
      )
    ) +
      geom_tile(
        colour = "grey90",
        linewidth = 0.15
      ) +
      scale_fill_gradient2(
        low = teal,
        mid = "white",
        high = purple,
        limits = c(-bound, bound),
        name = "Wald stat"
      ) +
      base_theme +
      theme(
        axis.text.x = element_text(
          angle = 90,
          hjust = 1,
          vjust = 0.5,
          size = FONT_AXIS_X,
          colour = "black"
        ),
        axis.text.y = element_text(
          size = FONT_AXIS_Y,
          colour = "black"
        ),
        strip.text = element_text(
          size = FONT_STRIP,
          face = "bold",
          colour = "black"
        )
      ) +
      labs(
        title = NULL,
        subtitle = NULL,
        x = NULL,
        y = NULL,
        caption = paste(
          "Genes selected by significant leading-edge frequency;",
          "tiles show original DE Wald statistics, not expression."
        )
      )

    save_panel(
      p,
      paste0(id, "_", sp),
      z,
      w = max(
        8,
        4 + 0.55 * length(comps)
      ),
      h = max(
        5,
        2.5 + 0.28 * nrow(top)
      )
    )
  }
}

# ============================================================
# 16. GMT GENE SET UTILITIES
# ============================================================

gmt_path <- function(sp) {

  file.path(
    root_dir,
    "data",
    "genesets",
    if (sp == "Human") {

      "24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt"
    } else {

      "24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt"
    }
  )
}

get_gmt <- function(sp) {

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("Install fgsea")
  }

  gs <- fgsea::gmtPathways(
    gmt_path(sp)
  )

  names(gs) <- canon(names(gs))

  stopifnot(
    !anyDuplicated(names(gs))
  )

  lapply(
    gs,
    function(g) {

      unique(
        trimws(
          g[!is.na(g) & nzchar(trimws(g))]
        )
      )
    }
  )
}

# ============================================================
# 17. SHARED SAMPLE/GROUP UTILITIES
# ============================================================

if (exists("groups", inherits = FALSE)) {
  rm(groups)
}

manifest_file <- file.path(
  de_dir,
  "ALL_COMPARISONS_manifest.csv"
)

if (file.exists(manifest_file)) {

  mf <- readr::read_csv(
    manifest_file,
    show_col_types = FALSE
  )

  groups <- dplyr::bind_rows(
    dplyr::transmute(
      mf,
      Species,
      Model,
      Group = Numerator,
      N = N_num
    ),
    dplyr::transmute(
      mf,
      Species,
      Model,
      Group = Denominator,
      N = N_den
    )
  ) %>%
    dplyr::distinct()
}

# ============================================================
# 18. SAMPLE-LEVEL PATHWAY SCORING
# ============================================================

score_samples <- function(
    accession,
    model,
    sp,
    paths
) {

  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Install DESeq2")
  }

  # Construct file stem

  stem <- gsub(
    "[^A-Za-z0-9_.-]+",
    "_",
    paste(
      accession,
      model,
      sep = "_"
    )
  )

  # Load original DESeq2 object

  obj <- readRDS(
    file.path(
      de_dir,
      paste0(stem, "_DESeq2.rds")
    )
  )

  # Load gene mapping

  mp <- readr::read_csv(
    file.path(
      de_dir,
      paste0(accession, "_gene_mapping.csv")
    ),
    show_col_types = FALSE
  )

  # Variance-stabilizing transformation

  V <- SummarizedExperiment::assay(
    DESeq2::varianceStabilizingTransformation(
      obj,
      blind = FALSE
    )
  )

  # Resolve duplicated gene symbols using mean expression

  ids <- tibble(
    GeneID = rownames(V),
    Mean = rowMeans(V)
  ) %>%
    dplyr::left_join(
      mp,
      by = "GeneID"
    ) %>%
    dplyr::filter(
      !is.na(Gene),
      nzchar(Gene)
    ) %>%
    dplyr::mutate(
      K = toupper(Gene)
    ) %>%
    dplyr::arrange(
      dplyr::desc(Mean),
      GeneID
    ) %>%
    dplyr::distinct(
      K,
      .keep_all = TRUE
    )

  # Construct gene-level expression matrix

  V <- V[
    ids$GeneID,
    ,
    drop = FALSE
  ]

  rownames(V) <- ids$K

  # Gene-wise z-score normalization

  vv <- t(scale(t(V)))

  vv <- vv[

    apply(
      vv,
      1,
      function(x) all(is.finite(x))
    ),
    ,
    drop = FALSE
  ]

  # Load species-specific gene sets

  gs <- get_gmt(sp)

  # Construct sample metadata

  result <- tibble(
    Sample_id = colnames(vv),
    Group = as.character(
      SummarizedExperiment::colData(obj)$Group
    ),
    Model = model,
    Species = sp
  )

  # Calculate sample-level pathway scores

  for (path in paths) {

    g <- intersect(
      toupper(gs[[canon(path)]]),
      rownames(vv)
    )

    if (length(g) < 3) {

      stop(
        "Insufficient genes for score: ",
        path
      )
    }

    result[[path]] <- colMeans(
      vv[g, , drop = FALSE]
    )
  }

  # Composite mitochondrial and translational activity score

  result$MITRA <- rowMeans(
    as.matrix(result[, mitra])
  )

  # ER proteostasis score

  result$ER_proteostasis <- result[[er]]

  result
}

# ============================================================
# PUBLICATION-READY HEATMAP FUNCTION
# Based directly on Figure 1C publication design
# ============================================================

# ------------------------------------------------------------
# 1. Abbreviated comparison labels
# ------------------------------------------------------------

compact_group_pub <- function(x) {

  x %>%
    stringr::str_replace_all("_", " ") %>%
    stringr::str_replace_all(
      c(
        "Poziotinib" = "PZ",
        "Resistance" = "Res",
        "Vehicle" = "Veh",
        "Natrosol" = "Nat",
        "BI-4142" = "B4142",
        "BI-1622" = "B1622"
      )
    ) %>%
    stringr::str_remove_all(
      "\\s+[0-9.]+\\s*(nM|uM|mgkg|mg/kg)\\b"
    ) %>%
    stringr::str_squish()
}

# ------------------------------------------------------------
# 2. Publication-ready pathway labels
# ------------------------------------------------------------

pretty_path_pub <- function(x) {

  label_map <- c(

    # Protein synthesis and import
    "Global Translation" = "Global translation",
    "Cyto-Ribosome" = "Cytosolic ribosome",
    "Cyto-Ribosome: Biogenesis" = "Cytosolic ribosome biog.",
    "Cytosolic Protein Import" = "Protein import",

    # OXPHOS
    "OXPHOS" = "OXPHOS",
    "OXPHOS: Complex I" = "Complex I",
    "OXPHOS: Complex II" = "Complex II",
    "OXPHOS: Complex III" = "Complex III",
    "OXPHOS: Complex IV" = "Complex IV",
    "OXPHOS: Complex V" = "Complex V",
    "OXPHOS: Complex I-IV" = "Complexes I-IV",
    "OXPHOS: MT-Ribosome" = "Mitochondrial ribosome",

    # Mitochondrial biogenesis
    "OXPHOS: MT-Biogenesis" =
      "Mitochondrial biogenesis",
    "OXPHOS: MT-Biogenesis: mtDNA replication" =
      "mtDNA replication",
    "OXPHOS: MT-Biogenesis: mtDNA transcription" =
      "mtDNA transcription",
    "OXPHOS: MT-Biogenesis: nDNA transcription" =
      "nDNA transcription",

    # Metabolism
    "Metabolism: Glycolysis" =
      "Glycolysis",
    "Metabolism: TCA Cycle" =
      "TCA cycle",
    "Metabolism: Fatty Acid Oxidation" =
      "Fatty acid oxidation",
    "Metabolism: Fatty Acid Synthesis" =
      "Fatty acid synthesis",
    "Metabolism: NADPH Synthesis-pentose Phosphate Cycle" =
      "Pentose phosphate pathway",
    "Metabolism: Nucleotide Synthesis" =
      "Nucleotide synthesis",
    "Metabolism: Folate Single Carbon Metabolism" =
      "Folate / one-carbon metabolism",

    # Cellular stress response
    "ISR" =
      "Integrated stress response",
    "ISR: Target-Gene" =
      "ISR target genes",
    "UPR MT/ER: Sensor/Initiator: UPR MT" =
      "Mitochondrial UPR sensors",
    "UPR MT/ER: Target-Gene: UPR MT" =
      "Mitochondrial UPR",
    "UPR MT/ER: Sensor/Initiator: UPR ER" =
      "ER UPR sensors",
    "UPR MT/ER: Target-Gene: UPR ER" =
      "ER UPR",
    "Mitophagy" =
      "Mitophagy",
    "Antioxidant Defenses" =
      "Antioxidant defenses",
    "mTOR" =
      "mTOR signaling",
    "HIF" =
      "HIF signaling",

    # Immune pathways
    "Innate Immune" =
      "Innate immunity",
    "Adaptive Immune" =
      "Adaptive immunity",
    "Innate Immune: Inflammation" =
      "Innate inflammation",
    "Innate Immune: Antigen Presentation" =
      "Innate antigen presentation",
    "Adaptive Immune: Antigen Presentation" =
      "Adaptive antigen presentation",
    "Adaptive Immune: Cytokines" =
      "Adaptive cytokines",
    "mtDNA/dsRNA Innate Immune" =
      "mtDNA/dsRNA immunity",
    "mtDNA/dsRNA Innate Immune: cGAS-STING" =
      "cGAS-STING signaling",
    "mtDNA/dsRNA Innate Immune: Inflammasome" =
      "Inflammasome signaling",
    "mtDNA/dsRNA Innate Immune: ZBP1" =
      "ZBP1 signaling",
    "Extracellular Matrix" =
      "Extracellular matrix",

    # Cell death, iron and RAAS
    "PANoptosis" = "PANoptosis",
    "Ferroptosis" = "Ferroptosis",
    "RAAS" = "RAAS signaling"
  )

  names(label_map) <- canon(names(label_map))

  result <- unname(label_map[canon(x)])

  # Retain original pathway label if no abbreviation exists
  result[is.na(result)] <- x[is.na(result)]

  result
}

# ------------------------------------------------------------
# 3. Biological module ordering
# ------------------------------------------------------------

module_order_pub <- c(
  "Protein",
  "OXPHOS",
  "Metabolism",
  "Stress response",
  "Immune",
  "PANoptosis",
  "Iron",
  "RAAS"
)

pretty_module_pub <- function(x) {

  dplyr::case_when(
    x %in% c(
      "Stress_Response",
      "Stress Response",
      "Stress response"
    ) ~ "Stress response",
    TRUE ~ as.character(x)
  )
}

# ------------------------------------------------------------
# 4. Dynamic NES scale with five integer labels
# ------------------------------------------------------------

make_nes_breaks_pub <- function(limits, n = 5) {

  lower <- ceiling(min(limits))
  upper <- floor(max(limits))

  # No integer exists within the observed range
  if (lower > upper) {
    return(numeric(0))
  }

  integer_breaks <- seq.int(lower, upper)

  # Use all available integers if fewer than five exist
  if (length(integer_breaks) <= n) {
    return(integer_breaks)
  }

  # Select five approximately evenly spaced integers
  breaks <- integer_breaks[
    round(
      seq(
        from = 1,
        to = length(integer_breaks),
        length.out = n
      )
    )
  ]

  # Retain zero when both positive and negative values exist
  if (
    0 %in% integer_breaks &&
    !0 %in% breaks &&
    length(breaks) > 2
  ) {

    interior <- seq.int(2, length(breaks) - 1)

    closest <- interior[
      which.min(abs(breaks[interior]))
    ]

    breaks[closest] <- 0
  }

  sort(unique(breaks))
}

# Compact comparison labels for the respiratory and MITRA gene heatmaps.
compact_gene_group <- function(x) {

  x %>%
    stringr::str_replace_all(
      "_",
      " "
    ) %>%
    stringr::str_replace_all(
      c(
        "Poziotinib" = "PZ",
        "BI-4142" = "B4142",
        "BI-1622" = "B1622",
        "Natrosol" = "Nat",
        "Vehicle" = "Veh"
      )
    ) %>%
    stringr::str_remove_all(
      "\\s+[0-9.]+\\s*(nM|uM|mgkg|mg/kg)\\b"
    ) %>%
    stringr::str_squish()
}

# The active publication heatmap implementation is defined below.
# The earlier, overwritten definition has been removed to avoid ambiguity.

# ============================================================
# PUBLICATION-STYLE HEATMAP HELPERS
# Similar visual language to Figure 1C
# ============================================================

if (!exists("teal"))   teal   <- "#2C7F91"
if (!exists("purple")) purple <- "#A14F8A"
if (!exists("grey"))   grey   <- "#9CA3AF"

if (!exists("species_colors")) {
  species_colors <- c(
    "Human" = "#3C5488",
    "Mouse" = "#D55E00"
  )
}

compact_group <- function(x) {
  x %>%
    stringr::str_replace_all("_", " ") %>%
    stringr::str_replace_all(c(
      "Poziotinib" = "PZ",
      "Resistance" = "Res",
      "Vehicle" = "Veh",
      "Natrosol" = "Nat",
      "BI-4142" = "B4142",
      "BI-1622" = "B1622",
      "TAK" = "TAK",
      "TDM1" = "TDM1",
      "Combo" = "Combo"
    )) %>%
    stringr::str_remove_all("\\s+[0-9.]+\\s*(nM|uM|mgkg|mg/kg)\\b") %>%
    stringr::str_squish()
}

make_integer_breaks <- function(x, n = 5, include_zero = TRUE) {
  x <- x[is.finite(x)]
  if (!length(x)) return(numeric(0))

  xmin <- min(x)
  xmax <- max(x)

  ints <- if (ceiling(xmin) <= floor(xmax)) {
    seq.int(ceiling(xmin), floor(xmax), by = 1)
  } else {
    numeric(0)
  }

  brks <- if (length(ints) > n) {
    ints[round(seq(1, length(ints), length.out = n))]
  } else {
    ints
  }

  if (include_zero && 0 >= xmin && 0 <= xmax && !0 %in% brks) {
    brks <- sort(unique(c(brks, 0)))
    if (length(brks) > n) {
      idx <- round(seq(1, length(brks), length.out = n))
      brks <- brks[idx]
      if (!0 %in% brks) {
        mid_idx <- ceiling(length(brks) / 2)
        brks[mid_idx] <- 0
        brks <- sort(unique(brks))
      }
    }
  }

  sort(unique(brks))
}

build_column_meta_pub <- function(comparisons,
                                  model_gap = 0.18,
                                  species_gap = 0.50) {

  cm <- meta %>%
    dplyr::filter(Comparison %in% comparisons) %>%
    dplyr::mutate(
      Species = factor(Species, levels = c("Human", "Mouse")),
      Short_label = paste0(
        compact_group(Numerator), " / ",
        compact_group(Denominator),
        dplyr::if_else(Unmatched, "\u2020", "")
      )
    ) %>%
    dplyr::group_by(Species, Model) %>%
    dplyr::mutate(
      Short_label = if (anyDuplicated(Short_label)) Label else Short_label,
      Short_label = stringr::str_replace(Short_label, " \\*$", "\u2020")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(Species, Model, Contrast_type, Drug, Time, Numerator, Denominator) %>%
    dplyr::mutate(
      Gap = dplyr::case_when(
        Species != dplyr::lag(Species, default = dplyr::first(Species)) ~ species_gap,
        Model   != dplyr::lag(Model,   default = dplyr::first(Model))   ~ model_gap,
        TRUE ~ 0
      ),
      X = dplyr::row_number() + cumsum(Gap)
    )

  stopifnot(!anyDuplicated(cm$Comparison))
  cm
}

heat_pub <- function(dat,
                     id,
                     path_spec,
                     w = NULL,
                     h = NULL,
                     module_gap = 0.18,
                     model_gap = 0.18,
                     species_gap = 0.50,
                     module_width = 4.4,
                     pathway_width = 6.8,
                     label_gap = 0.30,
                     x_font = 7.3,
                     pathway_font = 2.7,
                     module_font = 2.6,
                     model_font = 2.8,
                     species_font = 3.5,
                     caption_extra = NULL,
                     wrap_gemm = FALSE) {

  stopifnot(all(c("Pathway", "Display", "Biology") %in% names(path_spec)))

  path_spec <- path_spec %>%
    dplyr::mutate(Key = canon(Pathway))

  missing_paths <- setdiff(path_spec$Key, dat$Key)
  if (length(missing_paths)) {
    warning("Unavailable pathways for ", id, ": ",
            paste(missing_paths, collapse = "; "))
  }

  row_meta <- path_spec %>%
    dplyr::mutate(
      Gap = dplyr::if_else(
        Biology != dplyr::lag(Biology, default = Biology[1]),
        module_gap, 0
      ),
      Y0 = dplyr::row_number() + cumsum(Gap),
      Y  = max(Y0) + 1 - Y0
    )

  column_meta <- build_column_meta_pub(unique(dat$Comparison),
                                       model_gap = model_gap,
                                       species_gap = species_gap)

  observed <- dat %>%
    dplyr::filter(Key %in% row_meta$Key) %>%
    dplyr::select(Comparison, Key, NES, Q, Mark, Pathway_label, Species, Model) %>%
    dplyr::distinct()

  stopifnot(!anyDuplicated(observed[c("Comparison", "Key")]))

  z <- tidyr::expand_grid(
    Comparison = column_meta$Comparison,
    Key = row_meta$Key
  ) %>%
    dplyr::left_join(
      observed %>% dplyr::select(Comparison, Key, NES, Q, Mark),
      by = c("Comparison", "Key")
    ) %>%
    dplyr::left_join(column_meta, by = "Comparison") %>%
    dplyr::left_join(row_meta, by = "Key")

  nes_vals <- z$NES[is.finite(z$NES)]
  if (!length(nes_vals)) return(skip(id, "no finite NES values"))

  NES_LIMITS <- c(min(nes_vals), max(nes_vals))
  NES_BREAKS <- make_integer_breaks(nes_vals, n = 6, include_zero = TRUE)

  nes_col <- scales::div_gradient_pal(
    low = teal, mid = "white", high = purple, space = "Lab"
  )
  nes_scaled <- scales::rescale_mid(z$NES, from = NES_LIMITS, mid = 0)
  tile_cols <- nes_col(nes_scaled)
  tile_cols[is.na(tile_cols)] <- "#E5E5E5"

  rgb <- grDevices::col2rgb(tile_cols) / 255
  rgb_lin <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )
  lum <- colSums(rgb_lin * c(0.2126, 0.7152, 0.0722))
  z$Mark_color <- ifelse(lum < 0.179, "white", "#20252A")

  xleft  <- min(column_meta$X) - 0.5
  xright <- max(column_meta$X) + 0.5
  ytop   <- max(row_meta$Y) + 0.5

  module_x <- xleft - module_width - pathway_width - label_gap
  path_x   <- module_x + module_width + label_gap

  module_headers <- row_meta %>%
    dplyr::group_by(Biology) %>%
    dplyr::summarise(
      Ymin = min(Y) - 0.48,
      Ymax = max(Y) + 0.48,
      Ymid = mean(c(Ymin, Ymax)),
      .groups = "drop"
    )

  model_headers <- column_meta %>%
    dplyr::group_by(Species, Model) %>%
    dplyr::summarise(
      xmin = min(X) - 0.5,
      xmax = max(X) + 0.5,
      Xmid = mean(c(xmin, xmax)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Model_display = dplyr::if_else(Model == "CTG-2534", "CTG-\n2534", Model)
    )

  # Display-only line break; model identities and audit tables are unchanged.
  if (wrap_gemm) {
    model_headers$Model_display <- sub("-GEMM$", "\n-GEMM", as.character(model_headers$Model_display))
  }

  species_headers <- column_meta %>%
    dplyr::group_by(Species) %>%
    dplyr::summarise(
      xmin = min(X) - 0.5,
      xmax = max(X) + 0.5,
      Xmid = mean(c(xmin, xmax)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Header_color = unname(species_colors[as.character(Species)])
    )

  caption_text <- paste0(
    "* q < ", FDR, "; ** q < 0.05 (", FDR_COLUMN, "); ",
    "\u2020 unmatched control time; gray = unavailable."
  )
  if (!is.null(caption_extra)) {
    caption_text <- paste0(caption_text, " ", caption_extra)
  }

  p <- ggplot() +
    geom_tile(
      data = z,
      aes(X, Y, fill = NES),
      width = 1, height = 1,
      colour = "white", linewidth = 0.12
    ) +
    geom_text(
      data = dplyr::filter(z, !is.na(Mark), Mark != ""),
      aes(X, Y, label = Mark, colour = Mark_color),
      size = 2.1, fontface = "bold"
    ) +
    scale_colour_identity() +
    geom_rect(
      data = module_headers,
      aes(xmin = module_x, xmax = module_x + module_width, ymin = Ymin, ymax = Ymax),
      fill = "#F1F3F5", colour = NA
    ) +
    geom_text(
      data = module_headers,
      aes(x = module_x + 0.15, y = Ymid, label = Biology),
      hjust = 0, size = module_font, fontface = "bold", colour = "#303B45"
    ) +
    geom_text(
      data = row_meta,
      aes(x = path_x, y = Y, label = Display),
      hjust = 0, size = pathway_font, colour = "#20252A"
    ) +
    geom_segment(
      data = model_headers,
      aes(x = xmin + 0.06, xend = xmax - 0.06),
      y = ytop + 0.14, yend = ytop + 0.14,
      colour = "#8B949E", linewidth = 0.32
    ) +
    geom_text(
      data = model_headers,
      aes(x = Xmid, label = Model_display),
      y = ytop + 0.78, size = model_font, fontface = "bold",
      lineheight = 0.85, colour = "#20252A"
    ) +
    geom_segment(
      data = species_headers,
      aes(x = xmin, xend = xmax, colour = Header_color),
      y = ytop + 1.48, yend = ytop + 1.48,
      linewidth = 1.15
    ) +
    geom_text(
      data = species_headers,
      aes(x = Xmid, label = Species),
      y = ytop + 2.08, size = species_font, fontface = "bold",
      colour = "#20252A"
    ) +
    scale_fill_gradient2(
      low = teal, mid = "white", high = purple,
      midpoint = 0,
      limits = NES_LIMITS,
      breaks = NES_BREAKS,
      labels = scales::label_number(accuracy = 1),
      na.value = "#E5E5E5",
      name = "NES"
    ) +
    scale_x_continuous(
      breaks = column_meta$X,
      labels = column_meta$Short_label,
      limits = c(module_x - 0.25, xright + 0.12),
      expand = expansion(mult = 0)
    ) +
    scale_y_continuous(
      limits = c(0.5, ytop + 2.65),
      expand = expansion(mult = 0)
    ) +
    guides(
      fill = guide_colorbar(
        title.position = "left",
        barwidth = grid::unit(3.8, "cm"),
        barheight = grid::unit(0.42, "cm"),
        ticks = TRUE
      )
    ) +
    base_theme +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(
        size = x_font, angle = 45, hjust = 1, vjust = 1,
        colour = "#20252A", margin = margin(t = 3)
      ),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(size = 9, face = "bold"),
      legend.text = element_text(size = 8),
      legend.margin = margin(0, 0, 0, 0),
      plot.caption = element_text(size = 8, hjust = 0, lineheight = 1.1, margin = margin(t = 5)),
      plot.caption.position = "plot",
      plot.margin = margin(6, 10, 8, 7)
    ) +
    labs(x = NULL, y = NULL, title = NULL, caption = caption_text)

  save_panel(
    p, id, z,
    w = if (is.null(w)) max(8.5, 5.0 + 0.34 * nrow(column_meta)) else w,
    h = if (is.null(h)) max(3.6, 2.8 + 0.22 * nrow(row_meta)) else h
  )

  readr::write_csv(column_meta, file.path(out, paste0(id, "_comparison_labels.csv")))
  readr::write_csv(row_meta,    file.path(out, paste0(id, "_pathway_labels.csv")))
  invisible(p)
}

leading_rank_heat_pub <- function(dat,
                                  id,
                                  top_n = 24,
                                  x_font = 7.2,
                                  gene_font = 2.7,
                                  model_gap = 0.18,
                                  species_gap = 0.50,
                                  gene_gap = 0.10,
                                  gene_block_width = 3.8,
                                  label_width = 3.8,
                                  label_gap = 0.30,
                                  w = NULL,
                                  h = NULL) {

  le <- lead(dat %>% dplyr::filter(Sig))
  if (!nrow(le)) return(skip(id, "no significant leading edges"))

  species_list <- unique(le$Species)

  for (sp in species_list) {

    sub <- dplyr::filter(le, Species == sp)

    top <- sub %>%
      dplyr::distinct(Comparison, Gene) %>%
      dplyr::count(Gene, sort = TRUE, name = "Hits") %>%
      dplyr::arrange(dplyr::desc(Hits), Gene) %>%
      dplyr::slice_head(n = top_n)

    comps <- unique(sub$Comparison)

    z <- tryCatch(
      purrr::map_dfr(
        comps,
        function(cc) {
          read_rank(cc) %>%
            dplyr::mutate(Gene = toupper(Gene)) %>%
            dplyr::filter(Gene %in% toupper(top$Gene)) %>%
            dplyr::transmute(Comparison = cc, Gene = Gene, Wald = stat)
        }
      ),
      error = function(e) {
        skip(id, conditionMessage(e))
        NULL
      }
    )
    if (is.null(z) || !nrow(z)) next

    column_meta <- build_column_meta_pub(comps,
                                         model_gap = model_gap,
                                         species_gap = species_gap)

    row_meta <- top %>%
      dplyr::mutate(
        Gene = toupper(Gene),
        Gap = 0,
        Y0 = dplyr::row_number() + cumsum(Gap),
        Y  = max(Y0) + 1 - Y0
      )

    z <- tidyr::expand_grid(
      Comparison = column_meta$Comparison,
      Gene = row_meta$Gene
    ) %>%
      dplyr::left_join(z, by = c("Comparison", "Gene")) %>%
      dplyr::left_join(column_meta, by = "Comparison") %>%
      dplyr::left_join(row_meta, by = "Gene")

    wald_vals <- z$Wald[is.finite(z$Wald)]
    if (!length(wald_vals)) next

    WALD_LIMITS <- c(min(wald_vals), max(wald_vals))
    WALD_BREAKS <- make_integer_breaks(wald_vals, n = 5, include_zero = TRUE)

    xleft  <- min(column_meta$X) - 0.5
    xright <- max(column_meta$X) + 0.5
    ytop   <- max(row_meta$Y) + 0.5

    block_x <- xleft - gene_block_width - label_width - label_gap
    gene_x  <- block_x + gene_block_width + label_gap

    model_headers <- column_meta %>%
      dplyr::group_by(Model) %>%
      dplyr::summarise(
        xmin = min(X) - 0.5,
        xmax = max(X) + 0.5,
        Xmid = mean(c(xmin, xmax)),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        Model_display = dplyr::if_else(Model == "CTG-2534", "CTG-\n2534", Model)
      )

    p <- ggplot() +
      geom_tile(
        data = z,
        aes(X, Y, fill = Wald),
        width = 1, height = 1,
        colour = "white", linewidth = 0.12
      ) +
      geom_rect(
        xmin = block_x, xmax = block_x + gene_block_width,
        ymin = min(row_meta$Y) - 0.48,
        ymax = max(row_meta$Y) + 0.48,
        fill = "#F1F3F5", colour = NA
      ) +
      geom_text(
        x = block_x + 0.15,
        y = mean(range(row_meta$Y)),
        label = "Leading-edge genes",
        hjust = 0, size = 2.6, fontface = "bold", colour = "#303B45"
      ) +
      geom_text(
        data = row_meta,
        aes(x = gene_x, y = Y, label = Gene),
        hjust = 0, size = gene_font, fontface = "italic", colour = "#20252A"
      ) +
      geom_segment(
        data = model_headers,
        aes(x = xmin + 0.06, xend = xmax - 0.06),
        y = ytop + 0.14, yend = ytop + 0.14,
        colour = "#8B949E", linewidth = 0.32
      ) +
      geom_text(
        data = model_headers,
        aes(x = Xmid, label = Model_display),
        y = ytop + 0.78, size = 2.8, fontface = "bold",
        lineheight = 0.85, colour = "#20252A"
      ) +
      annotate(
        "segment",
        x = xleft, xend = xright,
        y = ytop + 1.48, yend = ytop + 1.48,
        colour = unname(species_colors[sp]), linewidth = 1.15
      ) +
      annotate(
        "text",
        x = mean(c(xleft, xright)),
        y = ytop + 2.08,
        label = sp, size = 3.5, fontface = "bold", colour = "#20252A"
      ) +
      scale_fill_gradient2(
        low = teal, mid = "white", high = purple,
        midpoint = 0,
        limits = WALD_LIMITS,
        breaks = WALD_BREAKS,
        labels = scales::label_number(accuracy = 1),
        na.value = "#E5E5E5",
        name = "Wald statistic"
      ) +
      scale_x_continuous(
        breaks = column_meta$X,
        labels = column_meta$Short_label,
        limits = c(block_x - 0.25, xright + 0.12),
        expand = expansion(mult = 0)
      ) +
      scale_y_continuous(
        limits = c(0.5, ytop + 2.65),
        expand = expansion(mult = 0)
      ) +
      guides(
        fill = guide_colorbar(
          title.position = "left",
          barwidth = grid::unit(3.8, "cm"),
          barheight = grid::unit(0.42, "cm"),
          ticks = TRUE
        )
      ) +
      base_theme +
      theme(
        panel.border = element_blank(),
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_text(
          size = x_font, angle = 45, hjust = 1, vjust = 1,
          colour = "#20252A", margin = margin(t = 3)
        ),
        plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "bottom",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 8),
        plot.caption = element_text(size = 8, hjust = 0, lineheight = 1.1, margin = margin(t = 5)),
        plot.caption.position = "plot",
        plot.margin = margin(6, 10, 8, 7)
      ) +
      labs(
        x = NULL, y = NULL, title = NULL,
        caption = paste0(
          "Top ", top_n,
          " recurrent significant leading-edge genes; tiles show original DESeq2 Wald statistics; gray = unavailable."
        )
      )

    out_id <- if (length(species_list) > 1) paste0(id, "_", sp) else id

    save_panel(
      p, out_id, z,
      w = if (is.null(w)) max(8.5, 5.0 + 0.34 * nrow(column_meta)) else w,
      h = if (is.null(h)) max(4.0, 2.4 + 0.19 * nrow(row_meta)) else h
    )

    readr::write_csv(column_meta, file.path(out, paste0(out_id, "_comparison_labels.csv")))
    readr::write_csv(row_meta,    file.path(out, paste0(out_id, "_gene_labels.csv")))
  }

  invisible(NULL)
}

# ============================================================
# Cross-species comparison utilities (Figures 6A–6C)
# ============================================================
# Select latest human contrasts and exact mouse comparisons using metadata.
f6_inputs <- function(require_resistance = FALSE) {
  h <- meta %>% dplyr::filter(Species == "Human",
    grepl("^Treatment_vs_control", Contrast_type, ignore.case = TRUE))
  if (!nrow(h)) stop("No human treatment/control contrasts in meta.")
  if (any(!is.finite(h$Time))) stop("Nonfinite human treatment times; inspect meta.")
  h <- h %>% dplyr::group_by(Dataset, Model, Drug) %>%
    dplyr::filter(Time == max(Time)) %>% dplyr::ungroup() %>%
    dplyr::arrange(Model, Dataset, Drug, Time, Comparison)
  # Retain all tied latest contrasts (e.g. doses); one vote per human model.
  h$Model_id <- paste(h$Dataset, h$Model, sep = " | ")
  if (dplyr::n_distinct(h$Model_id) != 5L)
    warning("Expected five human model IDs; using observed metadata inventory.")
  m <- meta %>% dplyr::filter(Species == "Mouse", Dataset == "GSE188446",
    Numerator == "TAK", Denominator == "Vehicle")
  if (nrow(m) != 1L) stop("Expected one GSE188446 TAK vs Vehicle contrast.")
  r <- meta %>% dplyr::filter(Species == "Mouse", Dataset == m$Dataset[[1]],
    Model == m$Model[[1]], Numerator == "Resistance", Denominator == "TAK")
  if (require_resistance && nrow(r) != 1L) stop("Expected one mouse Resistance vs TAK contrast.")
  list(h = h, m = m, r = r, nmodels = dplyr::n_distinct(h$Model_id))
}
f6_rows <- function() {
  tibble::tribble(
    ~Pathway, ~Display, ~Biology,
    "OXPHOS", "OXPHOS", "MITRA",
    "OXPHOS: MT-Ribosome", "MT-ribosome", "MITRA",
    "Cyto-Ribosome: Biogenesis", "Cyto-ribosome biog.", "MITRA",
    "Cytosolic Protein Import", "Protein import", "MITRA",
    "Global Translation", "Global translation", "Translation",
    "ISR", "ISR", "Stress response",
    "UPR MT/ER: Target-Gene: UPR MT", "MT UPR targets", "Stress response",
    "UPR MT/ER: Target-Gene: UPR ER", "ER UPR targets", "Stress response"
  ) %>% dplyr::mutate(Key = canon(Pathway))
}
f6_grid <- function(cm, rows) {
  obs <- d %>% dplyr::filter(Comparison %in% cm$Comparison, Key %in% rows$Key) %>%
    dplyr::select(Comparison, Key, NES, Q, Matched_size)
  if (anyDuplicated(obs[c("Comparison", "Key")])) stop("Duplicate contrast/pathway rows.")
  tidyr::expand_grid(Comparison = cm$Comparison, Key = rows$Key) %>%
    dplyr::left_join(obs, by = c("Comparison", "Key")) %>%
    dplyr::left_join(cm, by = "Comparison") %>% dplyr::left_join(rows, by = "Key") %>%
    dplyr::mutate(Available = is.finite(NES) & is.finite(Q) & Q >= 0 & Q <= 1,
      NES = dplyr::if_else(Available, NES, NA_real_),
      Mark = dplyr::case_when(Available & Q < .05 ~ "**",
                              Available & Q < FDR ~ "*", TRUE ~ ""))
}

# Preserve the original export order: data first, then PDF.
f6_save <- function(plot, id, dat, w, h) {
  write_panel_data(dat, id)
  save_white_pdf(plot, id, w, h, limitsize = FALSE)
  invisible(plot)
}

# Panel-specific font settings are passed explicitly to retain the original layout.
f6_theme <- function(axis_text = 10, axis_title = 11, legend = 9, strip = 9) base_theme + ggplot2::theme(
  plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
  panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
  axis.text = ggplot2::element_text(size = axis_text, colour = "#20252A"),
  axis.title = ggplot2::element_text(size = axis_title, face = "plain"),
  axis.line.x = ggplot2::element_line(colour = "#666666", linewidth = .45),
  axis.ticks.y = ggplot2::element_blank(),
  legend.position = "bottom", legend.box = "vertical",
  legend.spacing.y = grid::unit(.05, "cm"),
  legend.margin = ggplot2::margin(0,0,0,0),
  legend.box.margin = ggplot2::margin(0,0,0,0),
  legend.box.spacing = grid::unit(.12, "cm"),
  legend.title = ggplot2::element_text(size = legend),
  legend.text = ggplot2::element_text(size = legend),
  strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
  strip.text = ggplot2::element_text(size = strip, face = "bold", colour = "#303B45"),
  plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.1),
  plot.caption.position = "plot", plot.margin = ggplot2::margin(5,8,5,8))

# Observed range with at most five integer labels; retain narrow-range endpoints.
figure_observed_scale <- function(lim) {
  if (diff(lim) == 0) lim <- lim + c(-.01, .01)
  lo <- ceiling(lim[1]); hi <- floor(lim[2])
  br <- if (lo <= hi) seq.int(lo, hi) else numeric()
  if (length(br) > 5L) br <- br[round(seq(1, length(br), length.out = 5L))]
  if (lo <= 0 && hi >= 0 && !0 %in% br && length(br) > 2L) {
    k <- seq.int(2L, length(br) - 1L)
    br[k[which.min(abs(br[k]))]] <- 0
  }
  if (!length(br)) br <- lim
  br <- sort(unique(br))
  # Enough precision for narrow ranges (do not round distinct endpoints alike).
  fmt <- if (all(br == round(br))) scales::label_number(accuracy = 1) else
    function(x) format(x, digits = 8, trim = TRUE)
  list(limits = lim, breaks = br, formatter = fmt)
}


# Restored original publication heatmap implementation. Use this name explicitly
# for the earlier shared-coordinate layout; heat_pub() remains the active
# implementation used by existing panels (including Figure 3A).
heat_pub_legacy <- function(
  dat,
  id,
  title = NULL,
  paths = NULL,
  # Optional comparison inventory
  comparisons = NULL,
  # Export dimensions
  w = NULL,
  h = NULL,
  # Biological annotations
  show_modules = TRUE,
  # Spacing
  model_gap = 0.18,
  species_gap = 0.50,
  module_gap = 0.18,
  # Label block widths
  module_width = 4.8,
  pathway_width = 8.5,
  label_gap = 0.30,
  # Font sizes
  module_font = 2.5,
  pathway_font = 2.65,
  model_font = 2.75,
  species_font = 3.5,
  mark_font = 2.15,
  x_font = 7.4,
  legend_font = 8,
  caption_font = 8,
  # NES limits: panel-specific or global
  nes_scope = c("panel", "global")
) {
  nes_scope <- match.arg(nes_scope)
  # ==========================================================
  # A. SELECT PATHWAYS
  # ==========================================================
  if (is.null(paths)) {
    paths <- dat %>%
      dplyr::distinct(Key, .keep_all = TRUE) %>%
      dplyr::pull(Pathway_label)
  }
  path_spec <- tibble::tibble(
    Pathway = paths,
    Key = canon(paths),
    Display = pretty_path_pub(paths),
    Input_order = seq_along(paths)
  ) %>%
    dplyr::distinct(Key, .keep_all = TRUE)
  if (!nrow(path_spec)) {
    return(skip(id, "No pathways requested"))
  }
  # Obtain biological module assignments from global data
  # rather than only the currently plotted subset.
  module_lookup <- dplyr::bind_rows(
    dplyr::select(d, Key, Module),
    dplyr::select(dat, Key, Module)
  ) %>%
    dplyr::filter(
      Key %in% path_spec$Key,
      !is.na(Module)
    ) %>%
    dplyr::mutate(
      Biology = pretty_module_pub(Module)
    ) %>%
    dplyr::distinct(Key, Biology)
  # Avoid assigning conflicting modules silently
  if (anyDuplicated(module_lookup$Key)) {
    stop(id, ": conflicting biological module assignments.")
  }
  path_spec <- path_spec %>%
    dplyr::left_join(
      module_lookup,
      by = "Key"
    )
  # Fallback assignments for completely unavailable pathways
  path_spec <- path_spec %>%
    dplyr::mutate(
      Biology = dplyr::coalesce(
        Biology,
        dplyr::case_when(
          grepl(
            "^(global translation|cyto-ribosome|cytosolic protein)",
            Key
          ) ~ "Protein",
          grepl("^oxphos", Key) ~ "OXPHOS",
          grepl("^metabolism", Key) ~ "Metabolism",
          grepl(
            "^(isr|upr|mitophagy|antioxidant|mtor|hif)",
            Key
          ) ~ "Stress response",
          grepl(
            "^(innate|adaptive|mtdna/dsrna|extracellular matrix)",
            Key
          ) ~ "Immune",
          grepl("^panoptosis", Key) ~ "PANoptosis",
          grepl(
            "^(ferroptosis|iron|heme|transferrin|intracellular iron)",
            Key
          ) ~ "Iron",
          grepl("^raas", Key) ~ "RAAS",
          TRUE ~ "Other"
        )
      )
    )
  # Reorder modules, preserving requested pathway order
  # within each biological module.
  path_spec <- path_spec %>%
    dplyr::mutate(
      Module_order = match(
        Biology,
        module_order_pub
      ),
      Module_order = dplyr::coalesce(
        Module_order,
        999L
      )
    )
  if (show_modules) {
    path_spec <- path_spec %>%
      dplyr::arrange(
        Module_order,
        Input_order
      )
  } else {
    path_spec <- path_spec %>%
      dplyr::arrange(Input_order)
  }
  # ==========================================================
  # B. CALCULATE PATHWAY ROW POSITIONS
  # ==========================================================
  row_meta <- path_spec %>%
    dplyr::mutate(
      Gap = dplyr::if_else(
        Biology != dplyr::lag(
          Biology,
          default = Biology[1]
        ) & show_modules,
        module_gap,
        0
      ),
      Y0 = dplyr::row_number() + cumsum(Gap),
      Y = max(Y0) + 1 - Y0
    )
  missing_paths <- setdiff(
    row_meta$Key,
    dat$Key
  )
  if (length(missing_paths)) {
    warning(
      id,
      ": unavailable pathways retained as grey rows: ",
      paste(missing_paths, collapse = "; ")
    )
  }
  # ==========================================================
  # C. PREPARE COMPARISON METADATA
  # ==========================================================
  if (is.null(comparisons)) {
    comparisons <- unique(dat$Comparison)
  }
  column_meta <- meta %>%
    dplyr::filter(
      Comparison %in% comparisons
    ) %>%
    dplyr::mutate(
      Species = base::factor(
        Species,
        levels = c("Human", "Mouse")
      ),
      Short_label = paste0(
        compact_group_pub(Numerator),
        " / ",
        compact_group_pub(Denominator),
        dplyr::if_else(
          Unmatched,
          "\u2020",
          ""
        )
      )
    ) %>%
    dplyr::group_by(Species, Model) %>%
    dplyr::mutate(
      # Restore original labels if abbreviations are ambiguous
      Short_label = if (anyDuplicated(Short_label)) {
        Label
      } else {
        Short_label
      },
      Short_label = stringr::str_replace(
        Short_label,
        " \\*$",
        "\u2020"
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      Species,
      Model,
      Contrast_type,
      Drug,
      Time,
      Numerator,
      Denominator
    )
  if (!nrow(column_meta)) {
    return(skip(id, "No eligible comparisons"))
  }
  # Slightly widen tiles for figures containing very few
  # comparisons, particularly the CTG-2534 PDX panel.
  TILE_WIDTH <- max(
    1,
    5 / nrow(column_meta)
  )
  column_meta <- column_meta %>%
    dplyr::mutate(
      Gap = dplyr::case_when(
        Species != dplyr::lag(
          Species,
          default = dplyr::first(Species)
        ) ~ species_gap,
        Model != dplyr::lag(
          Model,
          default = dplyr::first(Model)
        ) ~ model_gap,
        TRUE ~ 0
      ),
      X = (
        dplyr::row_number() +
          cumsum(Gap)
      ) * TILE_WIDTH
    )
  stopifnot(
    !anyNA(column_meta$Species),
    !anyDuplicated(column_meta$Comparison),
    !anyDuplicated(row_meta$Key)
  )
  # ==========================================================
  # D. CONSTRUCT EXPLICIT FULL HEATMAP GRID
  # ==========================================================
  observed <- dat %>%
    dplyr::filter(
      Key %in% row_meta$Key,
      Comparison %in% column_meta$Comparison
    )
  stopifnot(
    !anyDuplicated(
      observed[c("Comparison", "Key")]
    )
  )
  # Missing or ineligible tests remain NA.
  # They are never substituted with NES = 0.
  z <- tidyr::expand_grid(
    Comparison = column_meta$Comparison,
    Key = row_meta$Key
  ) %>%
    dplyr::left_join(
      observed %>%
        dplyr::select(
          Comparison,
          Key,
          NES,
          Q,
          Mark,
          dplyr::any_of(
            c(
              "Matched_size",
              "pval",
              "leadingEdge"
            )
          )
        ),
      by = c("Comparison", "Key")
    ) %>%
    dplyr::left_join(
      column_meta,
      by = "Comparison"
    ) %>%
    dplyr::left_join(
      row_meta,
      by = "Key"
    )
  if (!any(is.finite(z$NES))) {
    return(skip(id, "No finite NES values"))
  }
  # ==========================================================
  # E. DYNAMIC NES LIMITS
  # ==========================================================
  # IMPORTANT: Calculate NES limits BEFORE computing
  # the text contrast.
  nes_values <- if (nes_scope == "global") {
    d$NES
  } else {
    z$NES
  }
  nes_values <- nes_values[
    is.finite(nes_values)
  ]
  NES_LIMITS <- range(nes_values)
  NES_MIN <- NES_LIMITS[1]
  NES_MAX <- NES_LIMITS[2]
  if (NES_MIN == NES_MAX) {
    stop(id, ": NES range has zero width.")
  }
  NES_BREAKS <- make_nes_breaks_pub(
    NES_LIMITS,
    n = 6
  )
  # ==========================================================
  # F. ADAPTIVE SIGNIFICANCE TEXT CONTRAST
  # ==========================================================
  nes_col <- scales::div_gradient_pal(
    low = teal,
    mid = "white",
    high = purple,
    space = "Lab"
  )
  nes_scaled <- scales::rescale_mid(
    z$NES,
    from = NES_LIMITS,
    mid = 0
  )
  tile_colors <- nes_col(nes_scaled)
  tile_colors[
    is.na(tile_colors)
  ] <- "#E5E5E5"
  rgb <- grDevices::col2rgb(
    tile_colors
  ) / 255
  rgb_lin <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )
  lum <- colSums(
    rgb_lin * c(
      0.2126,
      0.7152,
      0.0722
    )
  )
  z$Mark_color <- ifelse(
    lum < 0.179,
    "white",
    "#20252A"
  )
  # ==========================================================
  # G. HEATMAP BOUNDARIES
  # ==========================================================
  xleft <- min(column_meta$X) - TILE_WIDTH / 2
  xright <- max(column_meta$X) + TILE_WIDTH / 2
  ytop <- max(row_meta$Y) + 0.5
  ybottom <- min(row_meta$Y) - 0.5
  # ==========================================================
  # H. BIOLOGICAL MODULE AND PATHWAY LABEL POSITIONS
  # ==========================================================
  if (show_modules) {
    module_x <- xleft -
      module_width -
      pathway_width -
      label_gap
    path_x <- module_x +
      module_width +
      label_gap
    plot_xmin <- module_x - 0.25
  } else {
    path_x <- xleft -
      pathway_width -
      label_gap
    plot_xmin <- path_x - 0.25
  }
  module_headers <- row_meta %>%
    dplyr::group_by(Biology) %>%
    dplyr::summarise(
      Ymin = min(Y) - 0.48,
      Ymax = max(Y) + 0.48,
      Ymid = mean(c(Ymin, Ymax)),
      .groups = "drop"
    )
  # ==========================================================
  # I. MODEL HEADERS
  # ==========================================================
  model_headers <- column_meta %>%
    dplyr::group_by(Species, Model) %>%
    dplyr::summarise(
      xmin = min(X) - TILE_WIDTH / 2,
      xmax = max(X) + TILE_WIDTH / 2,
      Xmid = mean(c(xmin, xmax)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Model_display = dplyr::if_else(
        Model == "CTG-2534" &
          (xmax - xmin) < 3.5,
        "CTG-\n2534",
        as.character(Model)
      )
    )
  # ==========================================================
  # J. SPECIES HEADERS
  # ==========================================================
  species_headers <- column_meta %>%
    dplyr::group_by(Species) %>%
    dplyr::summarise(
      xmin = min(X) - TILE_WIDTH / 2,
      xmax = max(X) + TILE_WIDTH / 2,
      Xmid = mean(c(xmin, xmax)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Header_color = unname(
        species_colors[as.character(Species)]
      )
    )
  # ==========================================================
  # K. FIGURE DIMENSIONS
  # ==========================================================
  if (is.null(w)) {
    w <- max(
      6.0,
      3.2 + 0.21 * nrow(column_meta)
    )
    if (show_modules) {
      w <- w + 0.7
    }
  }
  if (is.null(h)) {
    h <- max(
      3.0,
      2.0 + 0.22 * nrow(row_meta)
    )
  }
  # ==========================================================
  # L. COMPACT FIGURE CAPTION
  # ==========================================================
  figure_caption <- stringr::str_wrap(
    paste0(
      "* q < ", FDR,
      "; ** q < 0.05 (",
      FDR_COLUMN,
      "); ",
      "\u2020 unmatched control time; ",
      "gray = unavailable."
    ),
    width = floor(w * 12)
  )
  # ==========================================================
  # M. GENERATE PUBLICATION-READY HEATMAP
  # ==========================================================
  p <- ggplot() +
    # --------------------------------------------------------
  # NES tiles
  # --------------------------------------------------------
  geom_tile(
    data = z,
    aes(
      x = X,
      y = Y,
      fill = NES
    ),
    width = TILE_WIDTH,
    height = 1,
    colour = "white",
    linewidth = 0.12
  ) +
    # --------------------------------------------------------
  # Adaptive significance annotations
  # --------------------------------------------------------
  geom_text(
    data = dplyr::filter(
      z,
      !is.na(Mark),
      Mark != ""
    ),
    aes(
      x = X,
      y = Y,
      label = Mark,
      colour = Mark_color
    ),
    size = mark_font,
    fontface = "bold"
  ) +
    # --------------------------------------------------------
  # Optional biological module blocks
  # --------------------------------------------------------
  {
    if (show_modules) {
      list(
        geom_rect(
          data = module_headers,
          aes(
            xmin = module_x,
            xmax = module_x + module_width,
            ymin = Ymin,
            ymax = Ymax
          ),
          fill = "#F1F3F5",
          colour = NA
        ),
        geom_text(
          data = module_headers,
          aes(
            x = module_x + 0.15,
            y = Ymid,
            label = Biology
          ),
          hjust = 0,
          size = module_font,
          fontface = "bold",
          colour = "#303B45"
        )
      )
    }
  } +
    # --------------------------------------------------------
  # Left-aligned pathway labels
  # --------------------------------------------------------
  geom_text(
    data = row_meta,
    aes(
      x = path_x,
      y = Y,
      label = Display
    ),
    hjust = 0,
    size = pathway_font,
    colour = "#20252A"
  ) +
    # --------------------------------------------------------
  # Thin horizontal rules below model names
  # --------------------------------------------------------
  geom_segment(
    data = model_headers,
    aes(
      x = xmin + 0.06,
      xend = xmax - 0.06
    ),
    y = ytop + 0.14,
    yend = ytop + 0.14,
    colour = "#8B949E",
    linewidth = 0.32
  ) +
    # --------------------------------------------------------
  # Model headings
  # --------------------------------------------------------
  geom_text(
    data = model_headers,
    aes(
      x = Xmid,
      label = Model_display
    ),
    y = ytop + 0.78,
    size = model_font,
    fontface = "bold",
    lineheight = 0.85,
    colour = "#20252A"
  ) +
    # --------------------------------------------------------
  # Species-specific colored annotation bars
  # --------------------------------------------------------
  geom_segment(
    data = species_headers,
    aes(
      x = xmin,
      xend = xmax,
      colour = Header_color
    ),
    y = ytop + 1.48,
    yend = ytop + 1.48,
    linewidth = 1.15
  ) +
    # --------------------------------------------------------
  # Species headings
  # --------------------------------------------------------
  geom_text(
    data = species_headers,
    aes(
      x = Xmid,
      label = Species
    ),
    y = ytop + 2.08,
    size = species_font,
    fontface = "bold",
    colour = "#20252A"
  ) +
    scale_colour_identity() +
    # --------------------------------------------------------
  # NES color gradient
  # --------------------------------------------------------
  scale_fill_gradient2(
    low = teal,
    mid = "white",
    high = purple,
    midpoint = 0,
    limits = NES_LIMITS,
    breaks = NES_BREAKS,
    labels = scales::label_number(
      accuracy = 1
    ),
    na.value = "#E5E5E5",
    name = "NES"
  ) +
    # --------------------------------------------------------
  # X-axis comparison labels
  # --------------------------------------------------------
  scale_x_continuous(
    breaks = column_meta$X,
    labels = column_meta$Short_label,
    limits = c(
      plot_xmin,
      xright + 0.12
    ),
    expand = expansion(mult = 0)
  ) +
    # --------------------------------------------------------
  # Y-axis boundaries
  # --------------------------------------------------------
  scale_y_continuous(
    breaks = NULL,
    limits = c(
      ybottom,
      ytop + 2.65
    ),
    expand = expansion(mult = 0)
  ) +
    # --------------------------------------------------------
  # NES color bar
  # --------------------------------------------------------
  guides(
    fill = guide_colorbar(
      title.position = "left",
      barwidth = grid::unit(3.8, "cm"),
      barheight = grid::unit(0.42, "cm"),
      ticks = TRUE
    )
  ) +
    # --------------------------------------------------------
  # Publication theme
  # --------------------------------------------------------
  base_theme +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(
        size = x_font,
        angle = 45,
        hjust = 1,
        vjust = 1,
        colour = "#20252A",
        margin = margin(t = 3)
      ),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(
        size = legend_font + 1,
        face = "bold"
      ),
      legend.text = element_text(
        size = legend_font
      ),
      legend.margin = margin(
        0, 0, 0, 0
      ),
      plot.caption = element_text(
        size = caption_font,
        hjust = 0,
        lineheight = 1.1,
        margin = margin(t = 5)
      ),
      plot.caption.position = "plot",
      plot.margin = margin(
        6, 7, 5, 7
      )
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = NULL,
      subtitle = NULL,
      caption = figure_caption
    )
  # ==========================================================
  # N. SAVE FIGURE AND UNDERLYING DATA
  # ==========================================================
  save_panel(
    p,
    id,
    z,
    w = w,
    h = h
  )
  # Save full comparison labels and doses
  readr::write_csv(
    column_meta,
    file.path(
      out,
      paste0(id, "_comparison_labels.csv")
    )
  )
  # Save pathway ordering and module assignments
  readr::write_csv(
    row_meta,
    file.path(
      out,
      paste0(id, "_pathway_labels.csv")
    )
  )
  # Save actual NES limits and legend breaks
  readr::write_csv(
    tibble::tibble(
      NES_min = NES_MIN,
      NES_max = NES_MAX,
      Scale_scope = nes_scope,
      Legend_breaks = paste(
        NES_BREAKS,
        collapse = "; "
      )
    ),
    file.path(
      out,
      paste0(id, "_NES_scale.csv")
    )
  )
  invisible(p)
}

# ============================================================
# Directional replicability: shared by Figures 2D and 3B
# ============================================================
# Bonferroni partial conjunction: test whether at least r models
# respond in the same specified direction. Missing evidence is p = 1.
partial_conjunction <- function(p, r) {
  p <- as.numeric(p)
  # Missing evidence contributes p = 1
  p[!is.finite(p)] <- 1
  p <- sort(
    pmin(
      1,
      pmax(0, p)
    )
  )
  M <- length(p)
  if (r < 1 || r > M) {
    stop(
      "Invalid partial conjunction replication requirement."
    )
  }
  min(
    1,
    (M - r + 1) * p[r]
  )
}

# Test the full prespecified gene universe, not a fixed number of genes.
# Preserve the original model grouping, within-model Bonferroni correction,
# two-direction correction, gene-level BY/BH adjustment and audit tables.
# write_results is a panel-specific function accepting (data, filename).
directional_gene_replicability <- function(gene_tests, candidate_universe, N_MODELS,
                                            MIN_REPLICATING_MODELS, GENE_FDR,
                                            FDR_METHOD, write_results) {
  # ============================================================
  # 9. CALCULATE DIRECTIONAL WALD P-VALUES
  # ============================================================
  #
  # One-sided normal-reference p-values are calculated
  # separately for positive and negative differential expression.
  # ============================================================
  gene_tests <- gene_tests %>%
    dplyr::mutate(
      # Evidence for upregulation
      P_up = dplyr::if_else(
        Tested,
        stats::pnorm(
          Wald,
          lower.tail = FALSE
        ),
        1
      ),
      # Evidence for downregulation
      P_down = dplyr::if_else(
        Tested,
        stats::pnorm(
          Wald,
          lower.tail = TRUE
        ),
        1
      )
    )
  write_results(
    gene_tests,
    "all_directional_gene_tests"
  )
  # ============================================================
  # 10. COMBINE EVIDENCE WITHIN EACH MODEL
  # ============================================================
  #
  # Different treatment contrasts within an experimental
  # model may reuse control samples.
  #
  # Bonferroni-adjusted minimum p-values provide a
  # dependence-robust model-level test.
  #
  # This tests whether a gene responds in a particular
  # direction in at least one eligible contrast per model.
  # ============================================================
  model_gene_tests <- gene_tests %>%
    dplyr::group_by(
      Gene,
      Dataset,
      Model
    ) %>%
    dplyr::summarise(
      N_contrasts = dplyr::n(),
      N_tested = sum(Tested),
      # Model-specific evidence for upregulation
      P_model_up = min(
        1,
        min(P_up) * N_contrasts
      ),
      # Model-specific evidence for downregulation
      P_model_down = min(
        1,
        min(P_down) * N_contrasts
      ),
      # Descriptive summaries
      Median_Wald = if (any(Tested)) {
        median(
          Wald[Tested]
        )
      } else {
        NA_real_
      },
      N_positive = sum(
        Tested & Wald > 0,
        na.rm = TRUE
      ),
      N_negative = sum(
        Tested & Wald < 0,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  write_results(
    model_gene_tests,
    "model_specific_gene_tests"
  )
  # ============================================================
  # 12. TEST DIRECTIONAL CROSS-MODEL REPLICABILITY
  # ============================================================
  #
  # Upregulation and downregulation are tested separately.
  #
  # The two directions are combined using a Bonferroni
  # correction before gene-level FDR adjustment.
  # ============================================================
  gene_replicability <- model_gene_tests %>%
    dplyr::group_by(Gene) %>%
    dplyr::summarise(
      N_models = dplyr::n_distinct(Model),
      N_models_tested = sum(
        N_tested > 0
      ),
      # Replicable positive response
      P_replication_up = partial_conjunction(
        P_model_up,
        r = MIN_REPLICATING_MODELS
      ),
      # Replicable negative response
      P_replication_down = partial_conjunction(
        P_model_down,
        r = MIN_REPLICATING_MODELS
      ),
      # Descriptive model counts
      N_models_up = sum(
        P_model_up < 0.05
      ),
      N_models_down = sum(
        P_model_down < 0.05
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      # Correct for testing both directions
      P_replication = pmin(
        1,
        2 * pmin(
          P_replication_up,
          P_replication_down
        )
      ),
      # Direction with stronger statistical evidence.
      # This is a descriptive direction annotation.
      Preferred_direction = dplyr::case_when(
        P_replication_down < P_replication_up ~
          "Down",
        P_replication_up < P_replication_down ~
          "Up",
        TRUE ~ "Tied"
      ),
      # Primary multiple-testing correction
      Q_replication = stats::p.adjust(
        P_replication,
        method = FDR_METHOD
      ),
      # Additional sensitivity analyses
      Q_replication_BY = stats::p.adjust(
        P_replication,
        method = "BY"
      ),
      Q_replication_BH = stats::p.adjust(
        P_replication,
        method = "BH"
      ),
      # Primary statistical selection
      Selected =
        Q_replication < GENE_FDR &
        N_models_tested >= MIN_REPLICATING_MODELS,
      # Sensitivity selection results
      Selected_BY =
        Q_replication_BY < GENE_FDR &
        N_models_tested >= MIN_REPLICATING_MODELS,
      Selected_BH =
        Q_replication_BH < GENE_FDR &
        N_models_tested >= MIN_REPLICATING_MODELS
    ) %>%
    dplyr::arrange(
      Q_replication,
      P_replication,
      Gene
    )
  stopifnot(
    all(
      gene_replicability$N_models == N_MODELS
    ),
    nrow(gene_replicability) ==
      length(candidate_universe)
  )
  # ============================================================
  # 13. DIRECTION-SPECIFIC FDR SENSITIVITY ANALYSIS
  # ============================================================
  #
  # Adjust across all 2G directional hypotheses.
  #
  # These results allow direction-specific statistical
  # claims to be distinguished from the primary gene-level
  # replicability selection.
  # ============================================================
  directional_tests <- gene_replicability %>%
    dplyr::select(
      Gene,
      N_models_tested,
      P_replication_up,
      P_replication_down
    ) %>%
    tidyr::pivot_longer(
      cols = c(
        P_replication_up,
        P_replication_down
      ),
      names_to = "Direction",
      values_to = "P_directional"
    ) %>%
    dplyr::mutate(
      Direction = dplyr::recode(
        Direction,
        "P_replication_up" = "Up",
        "P_replication_down" = "Down"
      ),
      Q_directional = stats::p.adjust(
        P_directional,
        method = FDR_METHOD
      ),
      Direction_supported =
        Q_directional < GENE_FDR &
        N_models_tested >= MIN_REPLICATING_MODELS
    )
  write_results(
    directional_tests,
    "directional_replication_tests"
  )
  directional_annotation <- directional_tests %>%
    dplyr::select(
      Gene,
      Direction,
      Q_directional,
      Direction_supported
    ) %>%
    tidyr::pivot_wider(
      names_from = Direction,
      values_from = c(
        Q_directional,
        Direction_supported
      )
    )
  gene_replicability <- gene_replicability %>%
    dplyr::left_join(
      directional_annotation,
      by = "Gene"
    )
  write_results(
    gene_replicability,
    "gene_replicability_ALL"
  )
  list(gene_tests = gene_tests, model_gene_tests = model_gene_tests,
       gene_replicability = gene_replicability,
       directional_tests = directional_tests,
       directional_annotation = directional_annotation)
}

} # End enrichment-dependent helper definitions.
