# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig2E"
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

  # Figure 2E: Fraction of respiratory complex genes selected.
  # Figure 2D exports the exact replicability-based selection inputs.
  # An explicit historical RDS override remains available for reproduction.
  input_rds <- Sys.getenv("EXON20_FIG2E_INPUT", unset = file.path(
    root_dir, "analyses", "manuscript-figures", "Fig2D", "results",
    "Fig2E_selection_inputs.rds"))
  if (!file.exists(input_rds)) {
    stop("Run Figure 2D first, or set EXON20_FIG2E_INPUT: ", input_rds)
  }
  selection_inputs <- readRDS(input_rds)
  required_names <- c("complex_selection_summary", "complex_spec", "FDR_METHOD",
                      "GENE_FDR", "MIN_REPLICATING_MODELS")
  if (!is.list(selection_inputs) || !all(required_names %in% names(selection_inputs))) {
    stop("Figure 2E input RDS must contain: ", paste(required_names, collapse = ", "))
  }
  complex_selection_summary <- selection_inputs$complex_selection_summary
  complex_spec <- selection_inputs$complex_spec
  FDR_METHOD <- selection_inputs$FDR_METHOD
  GENE_FDR <- selection_inputs$GENE_FDR
  MIN_REPLICATING_MODELS <- selection_inputs$MIN_REPLICATING_MODELS
  stopifnot(all(c("Complex", "Selected_Fraction", "Selected_Genes", "Total_Genes") %in%
                  names(complex_selection_summary)), "Complex" %in% names(complex_spec))

  p_complex_summary <- ggplot(
    complex_selection_summary,
    aes(
      x = factor(
        Complex,
        levels = rev(complex_spec$Complex)
      ),
      y = Selected_Fraction
    )
  ) +
    geom_col(
      fill = teal,
      width = 0.65
    ) +
    geom_text(
      aes(
        label = paste0(
          Selected_Genes,
          "/",
          Total_Genes
        )
      ),
      hjust = -0.15,
      size = 3.5
    ) +
    coord_flip() +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = expansion(mult = c(0, 0.25))
    ) +
    base_theme +
    theme(
      plot.title = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(
        colour = "#555555",
        linewidth = 0.4
      ),
      axis.text = element_text(
        size = 11,
        colour = "black"
      )
    ) +
    labs(
      x = NULL,
      y = "Fraction of respiratory complex genes selected",
      caption = paste0(
        FDR_METHOD,
        "-adjusted replicability q < ",
        GENE_FDR,
        "; at least ",
        MIN_REPLICATING_MODELS,
        " models."
      )
    )

  save_panel(
    p_complex_summary,
    "Fig2E_complex_gene_selection_fraction",
    complex_selection_summary,
    w = 5.5,
    h = 3.5
  )

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
