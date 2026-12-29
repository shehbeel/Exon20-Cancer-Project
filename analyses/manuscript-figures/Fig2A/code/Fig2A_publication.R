# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig2A"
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
  # Figure 2 | Temporal mitochondrial/metabolic remodeling
  # 2A | OXPHOS time course
  # Single-row publication layout
  # ============================================================

  # Shared dependencies are loaded automatically by the panel entry point.

  # ------------------------------------------------------------
  # 1. Publication-ready formatting parameters
  # ------------------------------------------------------------

  BI_COLOR <- "#315A94"
  PZ_COLOR <- "#CB9867"

  drug_colors <- c(
    "BI inhibitor" = BI_COLOR,
    "Poziotinib"   = PZ_COLOR
  )

  # Single-row figure dimensions
  FIG_WIDTH  <- 11
  FIG_HEIGHT <- 3

  # Line and point formatting
  LINE_WIDTH   <- 1.2
  POINT_SIZE   <- 3.5
  POINT_STROKE <- 1.1

  # Font sizes
  AXIS_FONT   <- 10
  TITLE_FONT  <- 12
  STRIP_FONT  <- 11
  LEGEND_FONT <- 10
  MARK_FONT   <- 3.5

  # Panel spacing
  PANEL_SPACING <- 0.45

  # ------------------------------------------------------------
  # 2. Experimental model ordering
  # ------------------------------------------------------------

  model_order <- c(
    "NCI-H2170-YVMA",
    "NCI-H1781",
    "AU565",
    "OE19",
    "CTG-2534"
  )

  # ------------------------------------------------------------
  # 3. Prepare OXPHOS enrichment data
  # ------------------------------------------------------------

  z <- pick(hresp, "OXPHOS") %>%
    dplyr::filter(
      is.finite(Time),
      is.finite(NES)
    ) %>%
    dplyr::mutate(

      # Standardize model-name hyphens
      Model = stringr::str_replace_all(
        Model,
        "[\u2013\u2212]",
        "-"
      ),

      # Group BI inhibitors for visualization only
      # Original Drug variable remains unchanged
      Drug_class = dplyr::case_when(
        Drug %in% c("BI-1622", "BI-4142") ~ "BI inhibitor",
        Drug == "Poziotinib" ~ "Poziotinib",
        TRUE ~ as.character(Drug)
      ),
      Drug_class = base::factor(
        Drug_class,
        levels = c(
          "BI inhibitor",
          "Poziotinib"
        )
      ),
      Model = base::factor(
        Model,
        levels = model_order
      ),

      # Retain control information in exported data
      # Not used for visual differentiation
      Control_type = base::factor(
        dplyr::if_else(
          Unmatched,
          "Unmatched control time",
          "Matched control"
        ),
        levels = c(
          "Matched control",
          "Unmatched control time"
        )
      )
    ) %>%
    dplyr::arrange(
      Model,
      Drug,
      Time
    )

  # ------------------------------------------------------------
  # 4. Generate figure
  # ------------------------------------------------------------

  if (nrow(z)) {

    # ----------------------------------------------------------
    # Validate input data
    # ----------------------------------------------------------

    if (anyNA(z$Model) || anyNA(z$Drug_class)) {
      stop(
        "Unexpected model or drug name in Figure 2A."
      )
    }

    # Check that individual drug trajectories are unambiguous
    if (anyDuplicated(z[c("Model", "Drug", "Time")])) {
      stop(
        "Multiple OXPHOS observations per model/drug/time."
      )
    }

    # ----------------------------------------------------------
    # Reduce overlap between significance annotations
    # ----------------------------------------------------------

    z <- z %>%
      dplyr::group_by(Model) %>%
      dplyr::mutate(
        Time_span = diff(range(Time)),
        Label_offset = 0.04 * Time_span
      ) %>%
      dplyr::ungroup() %>%
      dplyr::group_by(Model, Time) %>%
      dplyr::mutate(
        Overlap = sum(Mark != "") > 1 &
          diff(range(NES)) < 0.40,
        Mark_x = dplyr::case_when(
          Overlap & Drug_class == "BI inhibitor" ~
            Time - Label_offset,
          Overlap & Drug_class == "Poziotinib" ~
            Time + Label_offset,
          TRUE ~ Time
        )
      ) %>%
      dplyr::ungroup()

    # ----------------------------------------------------------
    # Compact figure caption
    # ----------------------------------------------------------

    figure_caption <- paste0(
      "* q < ", FDR,
      "; ** q < 0.05. FDR: ", FDR_COLUMN, ". ",
      "BI inhibitor: BI-1622 in NCI-H2170-YVMA; ",
      "BI-4142 in the other models.\n",
      "Lines are descriptive, not paired longitudinal ",
      "measurements. Minimum matched genes = ",
      MIN_MATCHED, "."
    )

    # ----------------------------------------------------------
    # Generate plot
    # ----------------------------------------------------------

    p <- ggplot2::ggplot(
      z,
      ggplot2::aes(
        x = Time,
        y = NES,
        colour = Drug_class,
        group = Drug
      )
    ) +

      # --------------------------------------------------------
    # Neutral NES reference line
    # --------------------------------------------------------

    ggplot2::geom_hline(
      yintercept = 0,
      colour = "#B4B4B4",
      linetype = "dashed",
      linewidth = 0.65
    ) +

      # --------------------------------------------------------
    # Treatment trajectories
    # --------------------------------------------------------

    ggplot2::geom_line(
      linewidth = LINE_WIDTH,
      lineend = "round"
    ) +

      # --------------------------------------------------------
    # Circular treatment markers
    # --------------------------------------------------------

    ggplot2::geom_point(
      shape = 16,
      size = POINT_SIZE
    ) +

      # --------------------------------------------------------
    # Significance annotations
    # --------------------------------------------------------

    ggplot2::geom_text(
      data = dplyr::filter(
        z,
        Mark != ""
      ),
      ggplot2::aes(
        x = Mark_x,
        label = Mark
      ),
      vjust = -0.9,
      size = MARK_FONT,
      fontface = "bold",
      show.legend = FALSE
    ) +

      # --------------------------------------------------------
    # Experimental model panels
    # All five models arranged in one horizontal row
    # Independent x-axes; shared y-axis
    # --------------------------------------------------------

    ggplot2::facet_wrap(
      ~Model,
      scales = "free_x",
      ncol = 5,
      nrow = 1
    ) +

      # --------------------------------------------------------
    # Drug-specific colors
    # --------------------------------------------------------

    ggplot2::scale_colour_manual(
      values = drug_colors,
      breaks = c(
        "BI inhibitor",
        "Poziotinib"
      )
    ) +

      # --------------------------------------------------------
    # Experimental treatment-time axis
    # --------------------------------------------------------

    ggplot2::scale_x_continuous(
      breaks = function(x) {
        if (max(x) < 20) {
          c(0.5, 2, 16)
        } else {
          c(6, 24)
        }
      },

      # Remove unnecessary trailing decimal zeros
      labels = function(x) {
        format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
      },
      expand = ggplot2::expansion(
        mult = c(0.10, 0.10)
      )
    ) +

      # --------------------------------------------------------
    # Shared NES scale across all experimental models
    # --------------------------------------------------------

    ggplot2::scale_y_continuous(
      breaks = scales::breaks_width(1),
      expand = ggplot2::expansion(
        mult = c(0.08, 0.12)
      )
    ) +

      # --------------------------------------------------------
    # Legend formatting
    # --------------------------------------------------------

    ggplot2::guides(
      colour = ggplot2::guide_legend(
        nrow = 1,
        override.aes = list(
          shape = 16,
          linewidth = LINE_WIDTH,
          size = POINT_SIZE
        )
      )
    ) +

      # --------------------------------------------------------
    # Shared manuscript theme
    # --------------------------------------------------------

    base_theme +

      # --------------------------------------------------------
    # Publication-ready minimalist theme
    # --------------------------------------------------------

    ggplot2::theme(

      # ------------------------------------------------------
      # Remove overall figure headings
      # ------------------------------------------------------

      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),

      # ------------------------------------------------------
      # White background
      # ------------------------------------------------------

      plot.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),
      panel.background = ggplot2::element_rect(
        fill = "white",
        colour = NA
      ),

      # ------------------------------------------------------
      # Remove gridlines
      # ------------------------------------------------------

      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),

      # ------------------------------------------------------
      # Light gray panel outlines
      # ------------------------------------------------------

      panel.border = ggplot2::element_rect(
        colour = "#B5B5B5",
        fill = NA,
        linewidth = 0.8
      ),

      # ------------------------------------------------------
      # Remove gray facet heading boxes
      # ------------------------------------------------------

      strip.background = ggplot2::element_blank(),

      # ------------------------------------------------------
      # Experimental model headings
      # ------------------------------------------------------

      strip.text = ggplot2::element_text(
        size = STRIP_FONT,
        face = "plain",
        colour = "black",
        margin = ggplot2::margin(b = 8)
      ),

      # ------------------------------------------------------
      # X-axis tick labels
      # ------------------------------------------------------

      axis.text.x = ggplot2::element_text(
        size = AXIS_FONT,
        colour = "#303030"
      ),

      # ------------------------------------------------------
      # Y-axis tick labels
      # ------------------------------------------------------

      axis.text.y = ggplot2::element_text(
        size = AXIS_FONT,
        colour = "#303030"
      ),

      # ------------------------------------------------------
      # Axis titles
      # ------------------------------------------------------

      axis.title.x = ggplot2::element_text(
        size = TITLE_FONT,
        face = "plain",
        margin = ggplot2::margin(t = 8)
      ),
      axis.title.y = ggplot2::element_text(
        size = TITLE_FONT,
        face = "plain",
        margin = ggplot2::margin(r = 8)
      ),

      # ------------------------------------------------------
      # Subtle axis ticks
      # ------------------------------------------------------

      axis.ticks = ggplot2::element_line(
        colour = "#555555",
        linewidth = 0.4
      ),
      axis.ticks.length = grid::unit(
        1.5,
        "mm"
      ),

      # ------------------------------------------------------
      # Horizontal spacing between panels
      # ------------------------------------------------------

      panel.spacing.x = grid::unit(
        PANEL_SPACING,
        "cm"
      ),
      panel.spacing.y = grid::unit(
        0,
        "cm"
      ),

      # ------------------------------------------------------
      # Centered horizontal legend below all panels
      # ------------------------------------------------------

      legend.position = "bottom",
      legend.justification = "center",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(
        size = LEGEND_FONT,
        colour = "black"
      ),
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.key.width = grid::unit(
        0.8,
        "cm"
      ),
      legend.key.height = grid::unit(
        0.4,
        "cm"
      ),
      legend.spacing.x = grid::unit(
        0.4,
        "cm"
      ),
      legend.spacing.y = grid::unit(
        0,
        "cm"
      ),
      legend.margin = ggplot2::margin(
        0, 0, 0, 0
      ),
      legend.box.margin = ggplot2::margin(
        0, 0, 0, 0
      ),

      # ------------------------------------------------------
      # Compact figure caption
      # ------------------------------------------------------

      plot.caption = ggplot2::element_text(
        size = 8,
        colour = "#444444",
        hjust = 0,
        lineheight = 1.1,
        margin = ggplot2::margin(t = 6)
      ),
      plot.caption.position = "plot",

      # ------------------------------------------------------
      # Prevent clipping
      # ------------------------------------------------------

      plot.margin = ggplot2::margin(
        t = 8,
        r = 12,
        b = 8,
        l = 10
      )
    ) +

      # --------------------------------------------------------
    # Axis labels and caption
    # --------------------------------------------------------

    ggplot2::labs(
      title = NULL,
      subtitle = NULL,
      x = "Treatment time (h)",
      y = "OXPHOS (NES)",
      caption = figure_caption
    )

    # ----------------------------------------------------------
    # Display figure
    # ----------------------------------------------------------

    preview_plot(p)
    # ----------------------------------------------------------
    # Save publication-ready figure
    # ----------------------------------------------------------

    write_panel_data(z, "Fig2A_OXPHOS_timecourse")

    # ----------------------------------------------------------
    # Explicit vector PDF output
    # ----------------------------------------------------------

    save_pdf(
      filename = file.path(plot_dir, "Fig2A_OXPHOS_timecourse.pdf"),
      plot = p,
      device = "pdf",
      width = FIG_WIDTH,
      height = FIG_HEIGHT,
      units = "in",
      bg = "white"
    )

    # ----------------------------------------------------------
    # Export underlying figure data
    # ----------------------------------------------------------

    readr::write_csv(
      z,
      file.path(
        out,
        "Fig2A_OXPHOS_timecourse.csv"
      )
    )
  } else {

    skip(
      "Fig2A",
      "OXPHOS missing"
    )
  }

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
