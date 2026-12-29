# Figure 1B | Significant pathway fractions
# Aggregate eligible comparison-pathway tests by species and biological module.
# Descriptive fractions only: contrasts and gene sets are not independent.
# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig1B"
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

  # Desired pathway module order (top to bottom)
  module_order <- c(
    "Protein",
    "OXPHOS",
    "Metabolism",
    "Stress Response",
    "Immune",
    "PANoptosis",
    "Iron",
    "RAAS"
  )

  # Denominator includes only finite, eligible pathway tests
  z <- d %>%
    dplyr::group_by(Species, Module) %>%
    dplyr::summarise(
      Tested = dplyr::n(),
      Up = sum(Sig & NES > 0),
      Down = sum(Sig & NES < 0),
      .groups = "drop"
    ) %>%
    tidyr::pivot_longer(
      c(Up, Down),
      names_to = "Direction",
      values_to = "Significant"
    ) %>%
    dplyr::mutate(
      Fraction = Significant / Tested *
        dplyr::if_else(Direction == "Up", 1, -1),

      # Rename Stress_Response
      Module = dplyr::recode(
        as.character(Module),
        "Stress_Response" = "Stress Response"
      ),

      # Reverse factor levels for horizontal plotting
      Module = factor(
        Module,
        levels = rev(module_order)
      )
    )

  # Wrap caption to prevent text clipping
  figure_caption <- stringr::str_wrap(
    paste(
      cap,
      "Contrasts and gene sets are not independent."
    ),
    width = 100
  )

  # Generate figure
  p <- ggplot(
    z,
    aes(
      x = Module,
      y = Fraction,
      fill = Direction
    )
  ) +

    # Horizontal bars
    geom_col(width = 0.75) +

    # Species-specific panels
    facet_wrap(~Species) +

    # Horizontal orientation
    coord_flip() +

    # Percentage axis
    scale_y_continuous(
      labels = function(x) scales::percent(abs(x)),
      expand = expansion(mult = c(0.05, 0.05))
    ) +

    # Maintain specified pathway order
    scale_x_discrete(drop = FALSE) +

    # Direction-specific colors
    scale_fill_manual(
      values = c(
        "Up" = purple,
        "Down" = teal
      ),
      breaks = c("Up", "Down")
    ) +

    # Global publication-ready theme
    base_theme +

    # Figure-specific formatting
    theme(
      axis.text.x = element_text(
        size = 13,
        colour = "black"
      ),

      axis.text.y = element_text(
        size = 13,
        colour = "black"
      ),

      axis.title.x = element_text(
        size = 14,
        face = "bold",
        margin = margin(t = 10)
      ),

      strip.text = element_text(
        size = 15,
        face = "bold"
      ),

      legend.text = element_text(size = 13),
      legend.title = element_text(size = 14),

      # Caption formatting
      plot.caption = element_text(
        size = 10,
        hjust = 0,
        lineheight = 1.2,
        margin = margin(t = 12)
      ),

      plot.caption.position = "plot",

      # Additional space around the figure
      plot.margin = margin(
        t = 10,
        r = 25,
        b = 20,
        l = 15
      ),

      plot.title = element_blank()
    ) +

    labs(
      title = NULL,
      subtitle = NULL,
      x = NULL,
      y = "Fraction of eligible comparison-pathway tests",
      fill = "Direction",
      caption = figure_caption
    )

  # Save publication-ready figure
  save_panel(
    p,
    "Fig1B_module_fractions",
    z,
    w = 8,
    h = 6
  )

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
