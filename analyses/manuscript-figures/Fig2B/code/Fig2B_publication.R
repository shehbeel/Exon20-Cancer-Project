# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig2B"
  project_root <- Sys.getenv("EXON20_ROOT", unset = "")
  if (!nzchar(project_root)) {
    script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    candidates <- c(getwd(), if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1L])))
    for (candidate in candidates) {
      candidate <- normalizePath(candidate, mustWork = FALSE)
      repeat {
        if (file.exists(file.path(candidate, "utils", "00-figure-helpers.R"))) {
          project_root <- candidate
          break
        }
        parent <- dirname(candidate)
        if (identical(parent, candidate)) break
        candidate <- parent
      }
      if (nzchar(project_root)) break
    }
  }
  if (!nzchar(project_root)) stop("Set EXON20_ROOT to the Exon20-Cancer-Project directory.")
  source(file.path(project_root, "utils", "00-figure-helpers.R"), local = TRUE)

  # ============================================================
  # Figure 2B: Integrated mitochondrial and metabolic remodeling
  # ============================================================
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Uses original fgsea NES, Q, Mark, d, meta, canon,
  # FDR and save_panel.
  #
  # Formatting changes only. No statistical recalculation.
  # ============================================================

  # ------------------------------------------------------------
  # 1. Figure formatting parameters
  # ------------------------------------------------------------

  W <- 12
  H <- 5.5

  MODEL_GAP  <- 0.18
  BLOCK_GAP  <- 1.00
  MODULE_GAP <- 0.18

  # Compact annotation columns
  MODULE_WIDTH  <- 3.3
  PATHWAY_WIDTH <- 6
  LABEL_GAP     <- 0.10

  MODULE_FONT  <- 3
  PATHWAY_FONT <- 2.65
  MODEL_FONT   <- 2.6
  BLOCK_FONT   <- 2.9
  SPECIES_FONT <- 3.5
  MARK_FONT    <- 2.6 #Asterisk
  X_AXIS_FONT  <- 7.7

  # ------------------------------------------------------------
  # 2. Define pathway inventory
  # ------------------------------------------------------------

  path_spec <- tibble::tribble(
    ~Pathway, ~Display, ~Biology,
    "OXPHOS: Complex I",
    "Complex I",
    "Respiratory\nmachinery",
    "OXPHOS: Complex II",
    "Complex II",
    "Respiratory\nmachinery",
    "OXPHOS: Complex III",
    "Complex III",
    "Respiratory\nmachinery",
    "OXPHOS: Complex IV",
    "Complex IV",
    "Respiratory\nmachinery",
    "OXPHOS: Complex V",
    "Complex V",
    "Respiratory\nmachinery",
    "OXPHOS: MT-Biogenesis: mtDNA replication",
    "mtDNA replication",
    "Mitochondrial\nbiogenesis",
    "OXPHOS: MT-Biogenesis: mtDNA transcription",
    "mtDNA transcription",
    "Mitochondrial\nbiogenesis",
    "OXPHOS: MT-Biogenesis: nDNA transcription",
    "nDNA transcription",
    "Mitochondrial\nbiogenesis",
    "Metabolism: Fatty Acid Oxidation",
    "Fatty acid oxidation",
    "Metabolic\nremodeling",
    "Metabolism: Fatty Acid Synthesis",
    "Fatty acid synthesis",
    "Metabolic\nremodeling",
    "Metabolism: NADPH Synthesis-pentose Phosphate Cycle",
    "Pentose phosphate pathway",
    "Metabolic\nremodeling",
    "Metabolism: Folate Single Carbon Metabolism",
    "Folate / one-carbon metabolism",
    "Metabolic\nremodeling"
  ) %>%
    dplyr::mutate(
      Key = canon(Pathway)
    )

  # ------------------------------------------------------------
  # 3. Calculate pathway row positions
  # ------------------------------------------------------------

  row_meta <- path_spec %>%
    dplyr::mutate(
      Gap = dplyr::if_else(
        Biology != dplyr::lag(
          Biology,
          default = Biology[1]
        ),
        MODULE_GAP,
        0
      ),
      Y0 = dplyr::row_number() + cumsum(Gap),
      Y = max(Y0) + 1 - Y0
    )

  # ------------------------------------------------------------
  # 4. Compact comparison labels
  # ------------------------------------------------------------
  # Display labels only.
  # Original comparison names and doses remain unchanged.
  # ------------------------------------------------------------

  compact_2b <- function(x) {

    x %>%
      stringr::str_replace_all(
        "_",
        " "
      ) %>%
      stringr::str_replace_all(
        c(
          "Poziotinib" = "PZ",
          "Natrosol"   = "Nat",
          "BI-4142"    = "B4142",
          "BI-1622"    = "B1622"
        )
      ) %>%
      stringr::str_remove_all(
        "\\s+[0-9.]+\\s*(nM|uM|mgkg|mg/kg)\\b"
      ) %>%

      # Remove unmatched-control display annotations
      stringr::str_remove_all(
        "\\s*\\[U\\]"
      ) %>%
      stringr::str_squish()
  }

  # ------------------------------------------------------------
  # 5. Define comparison blocks
  # ------------------------------------------------------------

  block_levels <- c(
    "Treatment vs control",
    "BI vs poziotinib"
  )

  column_meta <- meta %>%
    dplyr::filter(
      Species == "Human",
      grepl(
        "^Treatment_vs_control",
        Contrast_type
      ) |
        Contrast_type == "Drug_vs_drug_matched_time"
    ) %>%
    dplyr::mutate(
      Block = base::factor(
        dplyr::if_else(
          grepl(
            "^Treatment_vs_control",
            Contrast_type
          ),
          block_levels[1],
          block_levels[2]
        ),
        levels = block_levels
      ),

      # No [U] suffix in displayed comparison labels
      Short_label = paste0(
        compact_2b(Numerator),
        " / ",
        compact_2b(Denominator)
      )
    ) %>%
    dplyr::group_by(
      Block,
      Model
    ) %>%
    dplyr::mutate(

      # Use original labels when compact labels are duplicated
      Short_label = if (anyDuplicated(Short_label)) {

        as.character(Label)
      } else {

        Short_label
      },

      # Remove unmatched-control annotations from fallback labels
      Short_label = stringr::str_remove_all(
        Short_label,
        "\\s*\\[U\\]"
      ),
      Short_label = stringr::str_remove(
        Short_label,
        "\\s*\\*$"
      ),
      Short_label = stringr::str_remove_all(
        Short_label,
        "\u2020"
      ),
      Short_label = stringr::str_squish(
        Short_label
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      Block,
      Model,
      Time,
      Drug,
      Numerator,
      Denominator
    ) %>%
    dplyr::mutate(
      Gap = dplyr::case_when(
        Block != dplyr::lag(
          Block,
          default = dplyr::first(Block)
        ) ~ BLOCK_GAP,
        Model != dplyr::lag(
          Model,
          default = dplyr::first(Model)
        ) ~ MODEL_GAP,
        TRUE ~ 0
      ),
      X = dplyr::row_number() + cumsum(Gap)
    )

  # ------------------------------------------------------------
  # 6. Validate comparison inventory
  # ------------------------------------------------------------

  stopifnot(
    nrow(column_meta) > 0,
    !anyNA(column_meta$Block),
    !anyDuplicated(column_meta$Comparison),
    !anyDuplicated(row_meta$Key)
  )

  # Warn if removing unmatched-control annotations causes
  # duplicate displayed comparison labels.

  duplicate_labels <- column_meta %>%
    dplyr::count(
      Block,
      Model,
      Short_label
    ) %>%
    dplyr::filter(n > 1)

  if (nrow(duplicate_labels)) {

    warning(
      "Some displayed comparison labels are duplicated ",
      "after removing unmatched-control annotations."
    )

    print(duplicate_labels, n = Inf)
  }

  # Confirm direct contrast direction

  direct <- column_meta %>%
    dplyr::filter(
      Block == block_levels[2]
    )

  if (
    nrow(direct) &&
    !all(
      grepl(
        "^BI-(4142|1622)(_|$)",
        direct$Numerator
      ) &
      grepl(
        "^Poziotinib(_|$)",
        direct$Denominator
      )
    )
  ) {

    stop(
      "Unexpected direct contrast direction; ",
      "check meta before plotting."
    )
  }

  if (nrow(column_meta) != 29) {

    warning(
      "Expected 29 comparisons; found ",
      nrow(column_meta)
    )
  }

  print(
    dplyr::count(
      column_meta,
      Block,
      Model
    )
  )

  # ------------------------------------------------------------
  # 7. Construct complete heatmap grid
  # ------------------------------------------------------------
  # Unavailable results remain NA, never zero.
  # ------------------------------------------------------------

  observed <- d %>%
    dplyr::filter(
      Comparison %in% column_meta$Comparison,
      Key %in% row_meta$Key
    )

  stopifnot(
    !anyDuplicated(
      observed[c("Comparison", "Key")]
    )
  )

  missing <- setdiff(
    row_meta$Key,
    observed$Key
  )

  if (length(missing)) {

    warning(
      "Unavailable pathway rows: ",
      paste(
        missing,
        collapse = "; "
      )
    )
  }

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
      by = c(
        "Comparison",
        "Key"
      )
    ) %>%
    dplyr::left_join(
      column_meta,
      by = "Comparison"
    ) %>%
    dplyr::left_join(
      row_meta,
      by = "Key"
    )

  stopifnot(
    any(is.finite(z$NES))
  )

  # ------------------------------------------------------------
  # 8. Dynamic NES color scale
  # ------------------------------------------------------------
  # Use the observed NES minimum and maximum.
  # Display a maximum of five whole-number legend labels.
  # ------------------------------------------------------------

  NES_LIMITS <- range(
    z$NES[is.finite(z$NES)]
  )

  if (diff(NES_LIMITS) == 0) {

    stop("NES range has zero width.")
  }

  lo <- ceiling(NES_LIMITS[1])

  hi <- floor(NES_LIMITS[2])

  ints <- if (lo <= hi) {

    seq.int(lo, hi)
  } else {

    numeric(0)
  }

  NES_BREAKS <- if (length(ints) > 5) {

    ints[
      round(
        seq(
          1,
          length(ints),
          length.out = 5
        )
      )
    ]
  } else {

    ints
  }

  # Preserve the zero reference label when possible

  if (
    0 %in% ints &&
    !0 %in% NES_BREAKS &&
    length(NES_BREAKS) > 2
  ) {

    idx <- seq.int(
      2,
      length(NES_BREAKS) - 1
    )

    NES_BREAKS[
      idx[
        which.min(
          abs(NES_BREAKS[idx])
        )
      ]
    ] <- 0

    NES_BREAKS <- sort(
      NES_BREAKS
    )
  }

  # ------------------------------------------------------------
  # 9. Adaptive significance-marker contrast
  # ------------------------------------------------------------

  nes_pal <- scales::div_gradient_pal(
    low = teal,
    mid = "white",
    high = purple,
    space = "Lab"
  )

  cols <- nes_pal(
    scales::rescale_mid(
      z$NES,
      from = NES_LIMITS,
      mid = 0
    )
  )

  cols[is.na(cols)] <- "#E5E5E5"

  rgb <- grDevices::col2rgb(cols) / 255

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

  # ------------------------------------------------------------
  # 10. Calculate compact heatmap layout
  # ------------------------------------------------------------

  xleft <- min(column_meta$X) - 0.5

  xright <- max(column_meta$X) + 0.5

  yt <- max(row_meta$Y) + 0.5

  # Pathway label column
  path_x <- xleft - PATHWAY_WIDTH

  # Narrow biological category column
  module_x <- path_x - LABEL_GAP - MODULE_WIDTH

  # ------------------------------------------------------------
  # 11. Biological module headers
  # ------------------------------------------------------------

  module_headers <- row_meta %>%
    dplyr::group_by(
      Biology
    ) %>%
    dplyr::summarise(
      Ymin = min(Y) - 0.48,
      Ymax = max(Y) + 0.48,
      Ymid = mean(range(Y)),
      .groups = "drop"
    )

  # ------------------------------------------------------------
  # 12. Experimental model headers
  # ------------------------------------------------------------

  model_headers <- column_meta %>%
    dplyr::group_by(
      Block,
      Model
    ) %>%
    dplyr::summarise(
      xmin = min(X) - 0.5,
      xmax = max(X) + 0.5,
      Xmid = mean(range(X)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Model_display = dplyr::case_when(
        Model == "NCI-H2170-YVMA" ~
          "NCI-H2170-\nYVMA",
        TRUE ~ as.character(Model)
      )
    )

  # ------------------------------------------------------------
  # 13. Comparison block headers
  # ------------------------------------------------------------

  block_headers <- column_meta %>%
    dplyr::group_by(
      Block
    ) %>%
    dplyr::summarise(
      xmin = min(X) - 0.5,
      xmax = max(X) + 0.5,
      Xmid = mean(range(X)),
      .groups = "drop"
    )

  # ------------------------------------------------------------
  # 14. Generate publication-ready heatmap
  # ------------------------------------------------------------

  p <- ggplot2::ggplot() +

    # ----------------------------------------------------------
  # NES heatmap tiles
  # ----------------------------------------------------------

  ggplot2::geom_tile(
    data = z,
    ggplot2::aes(
      X,
      Y,
      fill = NES
    ),
    width = 1,
    height = 1,
    colour = "white",
    linewidth = 0.12
  ) +

    # ----------------------------------------------------------
  # Significance annotations
  # ----------------------------------------------------------

  ggplot2::geom_text(
    data = dplyr::filter(
      z,
      !is.na(Mark),
      Mark != ""
    ),
    ggplot2::aes(
      X,
      Y,
      label = Mark,
      colour = Mark_color
    ),
    size = MARK_FONT,
    fontface = "bold"
  ) +
    ggplot2::scale_colour_identity() +

    # ----------------------------------------------------------
  # Compact biological module blocks
  # ----------------------------------------------------------

  ggplot2::geom_rect(
    data = module_headers,
    ggplot2::aes(
      xmin = module_x,
      xmax = module_x + MODULE_WIDTH,
      ymin = Ymin,
      ymax = Ymax
    ),
    fill = "#F1F3F5",
    colour = NA
  ) +

    # ----------------------------------------------------------
  # Biological module labels
  # ----------------------------------------------------------

  ggplot2::geom_text(
    data = module_headers,
    ggplot2::aes(
      x = module_x + 0.15,
      y = Ymid,
      label = Biology
    ),
    hjust = 0,
    size = MODULE_FONT,
    fontface = "bold",
    lineheight = 0.9,
    colour = "#303B45"
  ) +

    # ----------------------------------------------------------
  # Pathway labels
  # ----------------------------------------------------------

  ggplot2::geom_text(
    data = row_meta,
    ggplot2::aes(
      x = path_x,
      y = Y,
      label = Display
    ),
    hjust = 0,
    size = PATHWAY_FONT,
    colour = "#20252A"
  ) +

    # ----------------------------------------------------------
  # Experimental model separator rules
  # ----------------------------------------------------------

  ggplot2::geom_segment(
    data = model_headers,
    ggplot2::aes(
      x = xmin + 0.06,
      xend = xmax - 0.06
    ),
    y = yt + 0.14,
    yend = yt + 0.14,
    colour = "#8B949E",
    linewidth = 0.32
  ) +

    # ----------------------------------------------------------
  # Experimental model labels
  # ----------------------------------------------------------

  ggplot2::geom_text(
    data = model_headers,
    ggplot2::aes(
      x = Xmid,
      label = Model_display
    ),
    y = yt + 0.67,
    size = MODEL_FONT,
    fontface = "bold",
    lineheight = 0.85,
    colour = "#20252A"
  ) +

    # ----------------------------------------------------------
  # Comparison block backgrounds
  # ----------------------------------------------------------

  ggplot2::geom_rect(
    data = block_headers,
    ggplot2::aes(
      xmin = xmin,
      xmax = xmax,
      ymin = yt + 1.2,
      ymax = yt + 1.95
    ),
    fill = "#F1F3F5",
    colour = NA
  ) +

    # ----------------------------------------------------------
  # Comparison block titles
  # ----------------------------------------------------------

  ggplot2::geom_text(
    data = block_headers,
    ggplot2::aes(
      x = Xmid,
      label = Block
    ),
    y = yt + 1.575,
    size = BLOCK_FONT,
    fontface = "bold",
    colour = "#303B45"
  ) +

    # ----------------------------------------------------------
  # Human species annotation bar
  # ----------------------------------------------------------

  ggplot2::annotate(
    "segment",
    x = xleft,
    xend = xright,
    y = yt + 2.12,
    yend = yt + 2.12,
    colour = unname(
      species_colors["Human"]
    ),
    linewidth = 1.15
  ) +
    ggplot2::annotate(
      "text",
      x = mean(
        c(xleft, xright)
      ),
      y = yt + 2.65,
      label = "Human",
      size = SPECIES_FONT,
      fontface = "bold",
      colour = "#20252A"
    ) +

    # ----------------------------------------------------------
  # NES color scale
  # ----------------------------------------------------------

  ggplot2::scale_fill_gradient2(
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

    # ----------------------------------------------------------
  # X-axis: comparison labels
  # ----------------------------------------------------------

  ggplot2::scale_x_continuous(
    breaks = column_meta$X,
    labels = column_meta$Short_label,
    limits = c(
      module_x - 0.25,
      xright + 0.12
    ),
    expand = ggplot2::expansion(
      mult = 0
    )
  ) +

    # ----------------------------------------------------------
  # Y-axis
  # ----------------------------------------------------------

  ggplot2::scale_y_continuous(
    limits = c(
      0.5,
      yt + 3.12
    ),
    expand = ggplot2::expansion(
      mult = 0
    )
  ) +

    # ----------------------------------------------------------
  # NES legend
  # ----------------------------------------------------------

  ggplot2::guides(
    fill = ggplot2::guide_colorbar(
      title.position = "left",
      barwidth = grid::unit(
        3.8,
        "cm"
      ),
      barheight = grid::unit(
        0.42,
        "cm"
      ),
      ticks = TRUE
    )
  ) +

    # ----------------------------------------------------------
  # Shared publication theme
  # ----------------------------------------------------------

  base_theme +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),

      # Tilted comparison labels
      axis.text.x = ggplot2::element_text(
        size = X_AXIS_FONT,
        angle = 45,
        hjust = 1,
        vjust = 1,
        colour = "#20252A",
        margin = ggplot2::margin(t = 3)
      ),
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),

      # Legend formatting
      legend.position = "bottom",
      legend.title = ggplot2::element_text(
        size = 9,
        face = "bold"
      ),
      legend.text = ggplot2::element_text(
        size = 8
      ),
      legend.margin = ggplot2::margin(
        0, 0, 0, 0
      ),

      # Figure caption
      plot.caption = ggplot2::element_text(
        size = 8,
        hjust = 0,
        lineheight = 1.1,
        margin = ggplot2::margin(t = 5)
      ),
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(
        6, 7, 5, 7
      )
    ) +

    # ----------------------------------------------------------
  # Cleaned figure caption
  # ----------------------------------------------------------

  ggplot2::labs(
    x = NULL,
    y = NULL,
    title = NULL,
    caption = paste0(
      "* q < ",
      FDR,
      "; ** q < 0.05 (",
      FDR_COLUMN,
      "); gray = unavailable."
    )
  )

  # ------------------------------------------------------------
  # 15. Display figure
  # ------------------------------------------------------------

  preview_plot(p)
  # ------------------------------------------------------------
  # 16. Save publication-ready figure
  # ------------------------------------------------------------

  id <- "Fig2B_integrated_mito_metabolism"


  write_panel_data(z, id)

  # ------------------------------------------------------------
  # 17. Explicit vector PDF export
  # ------------------------------------------------------------

  save_pdf(
    filename = file.path(plot_dir, paste0(id, ".pdf")),
    plot = p,
    device = "pdf",
    width = W,
    height = H,
    units = "in",
    bg = "white"
  )

  # ------------------------------------------------------------
  # 19. Export complete underlying heatmap data
  # ------------------------------------------------------------

  readr::write_csv(
    z,
    file.path(
      out,
      paste0(id, ".csv")
    )
  )

  # ------------------------------------------------------------
  # 20. Export comparison metadata
  # ------------------------------------------------------------
  # Original Unmatched column remains in the exported data.
  # ------------------------------------------------------------

  readr::write_csv(
    column_meta,
    file.path(
      out,
      paste0(
        id,
        "_comparison_labels.csv"
      )
    )
  )

  # ------------------------------------------------------------
  # 21. Export pathway metadata
  # ------------------------------------------------------------

  readr::write_csv(
    row_meta,
    file.path(
      out,
      paste0(
        id,
        "_pathway_labels.csv"
      )
    )
  )

  # ------------------------------------------------------------
  # 22. Export NES scale information
  # ------------------------------------------------------------

  readr::write_csv(
    tibble::tibble(
      NES_min = NES_LIMITS[1],
      NES_max = NES_LIMITS[2],
      Legend_breaks = paste(
        NES_BREAKS,
        collapse = "; "
      )
    ),
    file.path(
      out,
      paste0(
        id,
        "_NES_scale.csv"
      )
    )
  )

  # ------------------------------------------------------------
  # 23. Print completion summary
  # ------------------------------------------------------------

  message(
    "\nFigure 2B successfully generated."
  )

  message(
    "Number of pathways: ",
    nrow(row_meta)
  )

  message(
    "Number of comparisons: ",
    nrow(column_meta)
  )

  message(
    "NES range: ",
    round(NES_LIMITS[1], 3),
    " to ",
    round(NES_LIMITS[2], 3)
  )

  message(
    "Output directory: ",
    out
  )

  # ============================================================
  # END OF FIGURE 2B
  # ============================================================

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
