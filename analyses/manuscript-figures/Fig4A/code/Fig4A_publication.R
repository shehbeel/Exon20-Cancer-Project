# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig4A"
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
  # FIGURE 4A | Resistance-associated transcriptional landscape
  # ============================================================
  # Standalone publication-ready figure.
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Module labels: Left
  # Pathway labels: Right
  # Circle size: -log10(q)
  # Negative NES: Teal
  # Positive NES: Purple
  # ============================================================

  run_fig4A <- function(
      W = 6,
      H = 4.8,
      POINT_MIN = 2.4,
      POINT_MAX = 7,
      Q_FLOOR = 1e-12,
      SHOW_STARS = TRUE,
      ID = "Fig4A_resistance_NES_right_labels"
  ) {

    # ==========================================================
    # 1. VALIDATE ANALYSIS PARAMETERS
    # ==========================================================

    stopifnot(
      is.numeric(Q_FLOOR),
      length(Q_FLOOR) == 1L,
      is.finite(Q_FLOOR),
      Q_FLOOR > 0,
      Q_FLOOR < 0.05,
      POINT_MIN > 0,
      POINT_MAX > POINT_MIN
    )


    # ==========================================================
    # 2. SELECT RESISTANCE VERSUS TAK COMPARISON
    # ==========================================================

    rmeta <- meta %>%
      dplyr::filter(
        Species == "Mouse",
        Numerator == "Resistance",
        Denominator == "TAK"
      )

    if (nrow(rmeta) != 1L) {

      stop(
        "Expected exactly one mouse Resistance vs TAK contrast."
      )
    }

    rd <- d %>%
      dplyr::filter(
        Comparison == rmeta$Comparison[[1]]
      )

    if (anyDuplicated(rd$Key)) {

      stop(
        "Duplicate pathway keys in resistance contrast."
      )
    }

    # ==========================================================
    # 3. DEFINE BIOLOGICAL PATHWAYS AND MODULES
    # ==========================================================

    path_spec <- tibble::tribble(
      ~Pathway, ~Display, ~Biology,

      # --------------------------------------------------------
      # MITRA
      # --------------------------------------------------------

      "OXPHOS",
      "OXPHOS",
      "MITRA",
      "OXPHOS: MT-Ribosome",
      "Mitochondrial ribosome",
      "MITRA",
      "Cyto-Ribosome: Biogenesis",
      "Cytosolic ribosome biogenesis",
      "MITRA",
      "Cytosolic Protein Import",
      "Mitochondrial protein import",
      "MITRA",

      # --------------------------------------------------------
      # Metabolism
      # --------------------------------------------------------

      "Metabolism: Glycolysis",
      "Glycolysis",
      "Metabolism",
      "Metabolism: TCA Cycle",
      "TCA cycle",
      "Metabolism",
      "Metabolism: Fatty Acid Oxidation",
      "Fatty acid oxidation",
      "Metabolism",
      "Metabolism: Nucleotide Synthesis",
      "Nucleotide synthesis",
      "Metabolism",

      # --------------------------------------------------------
      # Stress and tissue response
      # --------------------------------------------------------

      "UPR MT/ER: Target-Gene: UPR ER",
      "ER UPR target genes",
      "Stress / tissue response",
      "Extracellular Matrix",
      "Extracellular matrix",
      "Stress / tissue response",
      "Innate Immune",
      "Innate immunity",
      "Stress / tissue response",
      "PANoptosis",
      "PANoptosis",
      "Stress / tissue response"
    ) %>%
      dplyr::mutate(
        Key = canon(Pathway)
      )

    stopifnot(
      !anyDuplicated(path_spec$Key)
    )

    # ==========================================================
    # 4. EXTRACT ORIGINAL ENRICHMENT STATISTICS
    # ==========================================================
    #
    # Only select required statistical columns.
    #
    # This avoids conflicting Module and Pathway columns
    # during the join.
    # ==========================================================

    resist_stats <- rd %>%
      dplyr::filter(
        Key %in% path_spec$Key
      ) %>%
      dplyr::select(
        Key,
        NES,
        Q,
        dplyr::any_of("Matched_size")
      )

    stopifnot(
      !anyDuplicated(resist_stats$Key)
    )

    # ----------------------------------------------------------
    # Join using Key ONLY
    # ----------------------------------------------------------

    audit <- path_spec %>%
      dplyr::left_join(
        resist_stats,
        by = "Key"
      ) %>%
      dplyr::mutate(
        Comparison = rmeta$Comparison[[1]],
        Available =
          is.finite(NES) &
          is.finite(Q) &
          Q >= 0 &
          Q <= 1,

        # Original significance thresholds

        Mark = dplyr::case_when(
          Available & Q < 0.05 ~ "**",
          Available & Q < FDR ~ "*",
          TRUE ~ ""
        ),

        # Enrichment direction

        Direction = dplyr::if_else(
          NES < 0,
          "Negative",
          "Positive"
        ),

        # Marker-size transformation.
        # The original q-value remains unchanged.

        Q_for_size = dplyr::if_else(
          Available,
          pmax(Q, Q_FLOOR),
          NA_real_
        ),
        Significance_score =
          -log10(Q_for_size),

        # Preserve biological module ordering

        Biology = factor(
          Biology,
          levels = unique(path_spec$Biology)
        ),

        # Reverse pathway levels so first pathway
        # appears at the top of its module.

        Display = factor(
          Display,
          levels = rev(path_spec$Display)
        )
      )

    # ==========================================================
    # 5. EXPORT PATHWAY COVERAGE AUDIT
    # ==========================================================

    readr::write_csv(
      audit,
      file.path(
        out,
        paste0(ID, "_pathway_coverage.csv")
      )
    )

    z <- audit %>%
      dplyr::filter(
        Available
      )

    if (!nrow(z)) {

      stop(
        "No eligible resistance pathway results. ",
        "Inspect pathway coverage CSV."
      )
    }

    if (any(!audit$Available)) {

      warning(
        "Unavailable pathways omitted: ",
        paste(
          audit$Pathway[!audit$Available],
          collapse = "; "
        )
      )
    }

    print(
      z %>%
        dplyr::select(
          Biology,
          Display,
          NES,
          Q,
          Mark
        ),
      n = Inf,
      width = Inf
    )

    # ==========================================================
    # 6. DYNAMIC CIRCLE-SIZE SCALE
    # ==========================================================
    #
    # Smaller q-value = larger circle.
    #
    # ggplot2 scales point sizes by area.
    #
    # Actual q-values are preserved in the legend.
    # ==========================================================

    size_upper <- max(
      -log10(0.05),
      z$Significance_score
    )

    q_ticks <- sort(
      unique(
        c(
          1,
          0.25,
          0.05,
          0.01,
          0.001,
          1e-6,
          Q_FLOOR
        )
      ),
      decreasing = TRUE
    )

    # Retain q-values within the size scale

    q_ticks <- q_ticks[

      q_ticks >= Q_FLOOR &
        -log10(q_ticks) <= size_upper + 1e-10
    ]

    # ----------------------------------------------------------
    # Maximum of five legend sizes
    # ----------------------------------------------------------

    if (length(q_ticks) > 5L) {

      # Preserve endpoints and q = 0.05

      idx <- unique(
        c(
          1L,
          match(0.05, q_ticks),
          length(q_ticks)
        )
      )

      remaining <- setdiff(
        seq_along(q_ticks),
        idx
      )

      if (length(remaining)) {

        extra <- min(
          5L - length(idx),
          length(remaining)
        )

        if (extra > 0L) {

          idx <- c(
            idx,
            remaining[
              round(
                seq(
                  1,
                  length(remaining),
                  length.out = extra
                )
              )
            ]
          )
        }
      }

      q_ticks <- q_ticks[
        sort(unique(idx))
      ]
    }

    # ----------------------------------------------------------
    # Legend labels in original q-value units
    # ----------------------------------------------------------

    size_labels <- vapply(
      q_ticks,
      function(q) {

        if (q < 0.001) {

          format(
            q,
            scientific = TRUE,
            digits = 1
          )
        } else {

          format(
            q,
            scientific = FALSE,
            trim = TRUE
          )
        }
      },
      character(1)
    )

    size_labels[q_ticks == Q_FLOOR] <- paste0(
      "<=",
      size_labels[q_ticks == Q_FLOOR]
    )

    # ==========================================================
    # 7. DYNAMIC NES RANGE AND STAR POSITIONS
    # ==========================================================

    xr <- range(
      c(0, z$NES)
    )

    xspan <- max(
      diff(xr),
      1
    )

    z <- z %>%
      dplyr::mutate(

        # Place significance asterisks beyond the circles

        Star_x = NES +
          ifelse(NES < 0, -1, 1) *
          0.10 * xspan,
        Star_hjust = ifelse(
          NES < 0,
          1,
          0
        )
      )

    # ----------------------------------------------------------
    # Automatically calculate height if H = NULL
    # ----------------------------------------------------------

    if (is.null(H)) {

      H <- max(
        4.5,
        2.0 + 0.28 * nrow(z)
      )
    }

    # ==========================================================
    # 8. FIGURE CAPTION
    # ==========================================================

    caption <- paste0(
      "Circle area increases with -log10(q); ",
      "size capped for q <= ",
      format(
        Q_FLOOR,
        scientific = TRUE,
        digits = 1
      ),
      ". ",
      if (SHOW_STARS) {

        paste0(
          "* q < ", FDR,
          "; ** q < 0.05. "
        )
      } else {

        ""
      },
      "q = ", FDR_COLUMN,
      "; minimum matched genes = ", MIN_MATCHED,
      ". Prespecified pathways; unavailable tests omitted and audited."
    )

    # ==========================================================
    # 9. PUBLICATION-READY LOLLIPOP PLOT
    # ==========================================================

    p <- ggplot2::ggplot(
      z,
      ggplot2::aes(
        x = NES,
        y = Display,
        colour = Direction
      )
    ) +

      # --------------------------------------------------------
    # Zero reference line
    # --------------------------------------------------------

    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "#B4B4B4",
      linewidth = 0.55
    ) +

      # --------------------------------------------------------
    # Lollipop stems
    # --------------------------------------------------------

    ggplot2::geom_segment(
      ggplot2::aes(
        x = 0,
        xend = NES,
        yend = Display
      ),
      linewidth = 0.8,
      show.legend = FALSE
    ) +

      # --------------------------------------------------------
    # Variable-size lollipop circles
    # --------------------------------------------------------

    ggplot2::geom_point(
      ggplot2::aes(
        size = Significance_score
      ),
      shape = 16
    ) +

      # --------------------------------------------------------
    # Biological modules on the LEFT
    # --------------------------------------------------------

    ggplot2::facet_grid(
      Biology ~ .,
      scales = "free_y",
      space = "free_y",
      switch = "y",
      labeller = ggplot2::labeller(
        Biology = function(x) {

          ifelse(
            x == "Stress / tissue response",
            "Stress / tissue\nresponse",
            x
          )
        }
      )
    ) +

      # --------------------------------------------------------
    # Pathway names on the RIGHT
    # --------------------------------------------------------

    ggplot2::scale_y_discrete(
      position = "right",
      drop = TRUE,
      expand = ggplot2::expansion(
        add = 0.60
      )
    ) +

      # --------------------------------------------------------
    # Manuscript enrichment colors
    # --------------------------------------------------------

    ggplot2::scale_colour_manual(
      values = c(
        "Negative" = teal,
        "Positive" = purple
      ),
      guide = "none"
    ) +

      # --------------------------------------------------------
    # Dynamic circle-size legend
    # --------------------------------------------------------

    ggplot2::scale_size_continuous(
      name = "q value",
      range = c(
        POINT_MIN,
        POINT_MAX
      ),
      limits = c(
        0,
        size_upper
      ),
      breaks = -log10(q_ticks),
      labels = size_labels
    ) +

      # --------------------------------------------------------
    # Dynamic NES axis
    # --------------------------------------------------------

    ggplot2::scale_x_continuous(
      breaks = scales::breaks_pretty(
        n = 5
      ),
      expand = ggplot2::expansion(
        mult = 0.12
      )
    ) +

      # --------------------------------------------------------
    # Circle-size legend appearance
    # --------------------------------------------------------

    ggplot2::guides(
      size = ggplot2::guide_legend(
        title.position = "left",
        nrow = 1,
        override.aes = list(
          colour = "#4B5563",
          shape = 16
        )
      )
    ) +

      # --------------------------------------------------------
    # Shared manuscript theme
    # --------------------------------------------------------

    base_theme +
      ggplot2::theme(

        # Remove main headings

        plot.title =
          ggplot2::element_blank(),
        plot.subtitle =
          ggplot2::element_blank(),

        # White background

        plot.background =
          ggplot2::element_rect(
            fill = "white",
            colour = NA
          ),
        panel.background =
          ggplot2::element_rect(
            fill = "white",
            colour = NA
          ),

        # Remove gridlines and panel borders

        panel.grid =
          ggplot2::element_blank(),
        panel.border =
          ggplot2::element_blank(),

        # ------------------------------------------------------
        # Biological module annotation blocks
        # ------------------------------------------------------

        strip.placement = "outside",
        strip.background =
          ggplot2::element_rect(
            fill = "#F1F3F5",
            colour = NA
          ),
        strip.text.y.left =
          ggplot2::element_text(
            angle = 0,
            size = 10,
            face = "bold",
            colour = "#303B45",
            lineheight = 0.95,
            margin = ggplot2::margin(
              5, 9, 5, 9
            )
          ),

        # Compact spacing between modules

        panel.spacing.y = grid::unit(
          0.18,
          "cm"
        ),

        # ------------------------------------------------------
        # Axis labels
        # ------------------------------------------------------

        axis.text = ggplot2::element_text(
          size = 10,
          colour = "#20252A"
        ),

        # Suppress pathway labels on left

        axis.text.y.left =
          ggplot2::element_blank(),

        # Display pathway labels on right

        axis.text.y.right =
          ggplot2::element_text(
            hjust = 0,
            size = 10,
            colour = "#20252A",
            margin = ggplot2::margin(
              l = 8
            )
          ),
        axis.ticks.y =
          ggplot2::element_blank(),
        axis.line.y =
          ggplot2::element_blank(),
        axis.line.x.bottom =
          ggplot2::element_line(
            colour = "#666666",
            linewidth = 0.45
          ),
        axis.title.x =
          ggplot2::element_text(
            size = 11,
            face = "bold"
          ),
        axis.title.y =
          ggplot2::element_blank(),

        # ------------------------------------------------------
        # Legend
        # ------------------------------------------------------

        legend.position = "bottom",
        legend.title =
          ggplot2::element_text(
            size = 9,
            face = "bold"
          ),
        legend.text =
          ggplot2::element_text(
            size = 9
          ),
        legend.key =
          ggplot2::element_blank(),
        legend.key.width =
          grid::unit(
            0.55,
            "cm"
          ),

        # ------------------------------------------------------
        # Caption
        # ------------------------------------------------------

        plot.caption =
          ggplot2::element_text(
            size = 8,
            hjust = 0,
            lineheight = 1.1,
            margin = ggplot2::margin(
              t = 5
            )
          ),
        plot.caption.position = "plot",

        # Outer margins

        plot.margin = ggplot2::margin(
          7, 10, 8, 8
        )
      ) +
      ggplot2::labs(
        title = NULL,
        subtitle = NULL,
        x = "NES (Resistance vs TAK)",
        y = NULL,
        caption = stringr::str_wrap(
          caption,
          width = floor(W * 12)
        )
      )

    # ==========================================================
    # 10. OPTIONAL SIGNIFICANCE ASTERISKS
    # ==========================================================

    if (SHOW_STARS) {

      p <- p +
        ggplot2::geom_text(
          data = dplyr::filter(
            z,
            Mark != ""
          ),
          ggplot2::aes(
            x = Star_x,
            label = Mark,
            hjust = Star_hjust
          ),
          colour = "#20252A",
          size = 3.2,
          fontface = "bold",
          show.legend = FALSE
        )
    }

    # ==========================================================
    # 11. EXPORT VECTOR PDF
    # ==========================================================

    save_pdf(
      filename = file.path(plot_dir, paste0(ID, ".pdf")),
      plot = p,
      device = "pdf",
      width = W,
      height = H,
      units = "in",
      bg = "white"
    )

    # ==========================================================
    # 13. EXPORT UNDERLYING PLOTTING DATA
    # ==========================================================

    readr::write_csv(
      z,
      file.path(
        out,
        paste0(ID, "_data.csv")
      )
    )

    # ----------------------------------------------------------
    # Export marker-size scaling information
    # ----------------------------------------------------------

    readr::write_csv(
      tibble::tibble(
        Q_floor = Q_FLOOR,
        Score_max = size_upper,
        Point_min_mm = POINT_MIN,
        Point_max_mm = POINT_MAX
      ),
      file.path(
        out,
        paste0(ID, "_size_scale.csv")
      )
    )

    # ==========================================================
    # 14. DISPLAY FIGURE AND RETURN RESULTS
    # ==========================================================

    preview_plot(p)
    invisible(
      list(
        plot = p,
        data = z,
        coverage = audit
      )
    )
  }

  # ============================================================
  # 15. GENERATE FIGURE 4A
  # ============================================================

  fig4A <- run_fig4A(
    W = 6,
    H = 5,
    POINT_MIN = 2.4,
    POINT_MAX = 7,
    Q_FLOOR = 1e-12,
    SHOW_STARS = TRUE
  )

  # ============================================================
  # END OF FIGURE 4A
  # ============================================================

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
