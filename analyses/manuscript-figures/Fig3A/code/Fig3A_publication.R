# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig3A"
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
  # FIGURE 3
  # MITRA: mitochondrial-cytosolic translational remodeling
  # ============================================================
  #
  # Shared dependencies are loaded automatically by the panel entry point.
  # Requires the publication-style heat_pub() function.
  #
  # This figure consolidates the original:
  #   Fig3A - MITRA core
  #   Fig3B - Mitochondrial ribosome
  #   Fig3C - Cytosolic translation
  #   Fig3D - Mitochondrial protein import
  #   Fig3F - Cross-species MITRA
  #
  # Parent pathways already represented in Figure 1C
  # are intentionally excluded.
  # 1. FORMATTING PARAMETERS
  # ============================================================

  W_3A <- 12.5
  H_3A <- 5.4

  MODEL_GAP_3A <- 0.18
  SPECIES_GAP_3A <- 0.50
  MODULE_GAP_3A <- 0.18

  MODULE_WIDTH_3A <- 2.8
  PATHWAY_WIDTH_3A <- 3.3

  X_FONT_3A <- 7.7
  PATHWAY_FONT_3A <- 2.75
  MODULE_FONT_3A <- 3
  MODEL_FONT_3A <- 2.75
  SPECIES_FONT_3A <- 3.5

  # Include mouse treatment and resistance comparisons
  # from the original Figure 3F.

  INCLUDE_MOUSE_3A <- TRUE

  # ============================================================
  # 2. DEFINE MECHANISTIC MITRA PATHWAYS
  # ============================================================

  fig3A_spec <- tibble::tribble(
    ~Pathway, ~Display, ~Biology,

    # ----------------------------------------------------------
    # A. Mitochondrial translation machinery
    # ----------------------------------------------------------

    "OXPHOS: MT-Ribosome Subunits: Small",
    "Small subunit (28S)",
    "Mitochondrial\ntranslation",
    "OXPHOS: MT-Ribosome Subunits: Large",
    "Large subunit (39S)",
    "Mitochondrial\ntranslation",
    "OXPHOS: MT-Ribosome: Biogenesis/Assembly",
    "Biogenesis / assembly",
    "Mitochondrial\ntranslation",

    # ----------------------------------------------------------
    # B. Cytosolic translation machinery
    # ----------------------------------------------------------

    "Cyto-Ribosome: Subunits: 40S",
    "40S subunit",
    "Cytosolic\ntranslation",
    "Cyto-Ribosome: Subunits: 60S",
    "60S subunit",
    "Cytosolic\ntranslation",
    "Cyto-Ribosome: Biogenesis: 40S",
    "40S biogenesis",
    "Cytosolic\ntranslation",
    "Cyto-Ribosome: Biogenesis: 60S",
    "60S biogenesis",
    "Cytosolic\ntranslation",

    # ----------------------------------------------------------
    # C. Mitochondrial protein import machinery
    # ----------------------------------------------------------

    "Cytosolic Protein Import: Tomm",
    "TOMM complex",
    "Mitochondrial\nprotein import",
    "Cytosolic Protein Import: Timm",
    "TIMM complex",
    "Mitochondrial\nprotein import",
    "Cytosolic Protein Import: Pre-sequence Cleavage",
    "Pre-sequence cleavage",
    "Mitochondrial\nprotein import",
    "Cytosolic Protein Import: Thioprotein Import",
    "Thioprotein import",
    "Mitochondrial\nprotein import"
  ) %>%
    dplyr::mutate(
      Key = canon(Pathway)
    )

  stopifnot(
    !anyDuplicated(fig3A_spec$Key)
  )

  # ============================================================
  # 3. AUDIT OVERLAP WITH FIGURE 1C
  # ============================================================

  fig1C_paths <- c(
    "Global Translation",
    "Cyto-Ribosome: Biogenesis",
    "Cytosolic Protein Import",
    "OXPHOS",
    "OXPHOS: MT-Ribosome",
    "OXPHOS: MT-Biogenesis",
    "Metabolism: Glycolysis",
    "Metabolism: TCA Cycle",
    "Metabolism: Nucleotide Synthesis",
    "ISR",
    "UPR MT/ER: Target-Gene: UPR MT",
    "UPR MT/ER: Target-Gene: UPR ER",
    "Mitophagy",
    "HIF",
    "Innate Immune",
    "Adaptive Immune",
    "mtDNA/dsRNA Innate Immune",
    "PANoptosis",
    "Ferroptosis",
    "RAAS"
  )

  fig3_overlap <- intersect(
    fig3A_spec$Key,
    canon(fig1C_paths)
  )

  if (length(fig3_overlap)) {

    warning(
      "Figure 3A contains pathways already shown in Figure 1C: ",
      paste(
        fig3_overlap,
        collapse = "; "
      )
    )
  } else {

    message(
      "Figure 3A: no identical pathway rows shared with Figure 1C."
    )
  }

  # ============================================================
  # 4. PREPARE HUMAN AND MOUSE COMPARISONS
  # ============================================================

  if (INCLUDE_MOUSE_3A) {

    fig3A_dat <- dplyr::bind_rows(

      # Human inhibitor-response comparisons
      hresp,

      # Mouse TAK treatment comparisons
      dplyr::filter(
        mresp,
        Numerator == "TAK"
      ),

      # Mouse resistance-associated comparisons
      resist
    )
  } else {

    # Human-only alternative
    fig3A_dat <- hresp
  }

  # ------------------------------------------------------------
  # Remove exactly duplicated observations
  # ------------------------------------------------------------

  fig3A_dat <- fig3A_dat %>%
    dplyr::distinct()

  if (
    anyDuplicated(
      fig3A_dat[c("Comparison", "Key")]
    )
  ) {

    stop(
      "Conflicting duplicate comparison/pathway observations ",
      "in Figure 3A."
    )
  }

  stopifnot(
    nrow(fig3A_dat) > 0
  )

  # ============================================================
  # 5. AUDIT COMPARISON INVENTORY
  # ============================================================

  fig3A_comparisons <- fig3A_dat %>%
    dplyr::distinct(
      Dataset,
      Species,
      Model,
      Comparison,
      Numerator,
      Denominator,
      Contrast_type
    ) %>%
    dplyr::arrange(
      Species,
      Model,
      Contrast_type,
      Numerator,
      Denominator
    )

  fig3A_inventory <- fig3A_comparisons %>%
    dplyr::count(
      Species,
      Model,
      Contrast_type,
      name = "N_comparisons"
    )

  print(
    fig3A_inventory,
    n = Inf,
    width = Inf
  )

  readr::write_csv(
    fig3A_inventory,
    file.path(
      out,
      "Fig3A_MITRA_comparison_inventory.csv"
    )
  )

  # ============================================================
  # 6. AUDIT PATHWAY COVERAGE
  # ============================================================
  #
  # Missing pathway results remain NA.
  # They must not be represented as NES = 0.
  # ============================================================

  observed_3A <- fig3A_dat %>%
    dplyr::filter(
      Key %in% fig3A_spec$Key
    ) %>%
    dplyr::select(
      Comparison,
      Key,
      NES,
      Q
    )

  fig3A_coverage <- tidyr::expand_grid(
    Comparison = fig3A_comparisons$Comparison,
    Key = fig3A_spec$Key
  ) %>%
    dplyr::left_join(
      fig3A_comparisons,
      by = "Comparison"
    ) %>%
    dplyr::left_join(
      fig3A_spec,
      by = "Key"
    ) %>%
    dplyr::left_join(
      observed_3A,
      by = c("Comparison", "Key")
    ) %>%
    dplyr::mutate(
      Available = is.finite(NES) & is.finite(Q),
      Significant = Available & Q < FDR
    )

  # ------------------------------------------------------------
  # Summarize pathway availability across species
  # ------------------------------------------------------------

  fig3A_coverage_summary <- fig3A_coverage %>%
    dplyr::group_by(
      Species,
      Biology,
      Pathway,
      Display
    ) %>%
    dplyr::summarise(
      N_comparisons = dplyr::n(),
      N_available = sum(Available),
      N_significant = sum(Significant),
      N_negative = sum(
        Available & NES < 0,
        na.rm = TRUE
      ),
      N_positive = sum(
        Available & NES > 0,
        na.rm = TRUE
      ),
      N_significant_negative = sum(
        Significant & NES < 0,
        na.rm = TRUE
      ),
      N_significant_positive = sum(
        Significant & NES > 0,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Availability_fraction =
        N_available / N_comparisons,
      Significant_fraction = dplyr::if_else(
        N_available > 0,
        N_significant / pmax(N_available, 1),
        NA_real_
      )
    )

  print(
    fig3A_coverage_summary,
    n = Inf,
    width = Inf
  )

  readr::write_csv(
    fig3A_coverage,
    file.path(
      out,
      "Fig3A_MITRA_pathway_coverage_ALL.csv"
    )
  )

  readr::write_csv(
    fig3A_coverage_summary,
    file.path(
      out,
      "Fig3A_MITRA_pathway_coverage_summary.csv"
    )
  )

  # ============================================================
  # 7. CHECK FOR COMPLETELY UNAVAILABLE PATHWAYS
  # ============================================================

  missing_paths_3A <- setdiff(
    fig3A_spec$Key,
    observed_3A$Key[
      is.finite(observed_3A$NES)
    ]
  )

  if (length(missing_paths_3A)) {

    warning(
      "The following pathways are unavailable and will ",
      "be retained as gray rows: ",
      paste(
        missing_paths_3A,
        collapse = "; "
      )
    )
  }

  # ============================================================
  # 8. GENERATE INTEGRATED PUBLICATION-READY HEATMAP
  # ============================================================

  caption_3A <- if (INCLUDE_MOUSE_3A) {

    paste0(
      "Human inhibitor responses and mouse TAK treatment ",
      "and resistance-associated contrasts. ",
      "Cross-species comparisons use corresponding curated ",
      "pathway labels, not inferred gene orthologs."
    )
  } else {

    "Human inhibitor-versus-available-control comparisons."
  }

  # Automatically increase width when more comparisons
  # are included.

  W_3A <- max(
    W_3A,
    4.0 + 0.28 * nrow(fig3A_comparisons)
  )

  p3A <- heat_pub(
    dat = fig3A_dat,
    id = "Fig3A_MITRA_integrated",
    path_spec = fig3A_spec,
    w = W_3A,
    h = H_3A,
    module_gap = MODULE_GAP_3A,
    model_gap = MODEL_GAP_3A,
    species_gap = SPECIES_GAP_3A,
    module_width = MODULE_WIDTH_3A,
    pathway_width = PATHWAY_WIDTH_3A,
    label_gap = 0.30,
    x_font = X_FONT_3A,
    pathway_font = PATHWAY_FONT_3A,
    module_font = MODULE_FONT_3A,
    model_font = MODEL_FONT_3A,
    species_font = SPECIES_FONT_3A,
    wrap_gemm = TRUE,
    caption_extra = stringr::str_wrap(
      caption_3A,
      width = 105
    )
  )

  # Preview the final heatmap, including the display-only GEMM line break.
  if (inherits(p3A, "ggplot")) preview_plot(p3A)

  # ============================================================
  # 9. EXPORT ACTUAL NES COLOR SCALE
  # ============================================================

  nes_values_3A <- observed_3A$NES[
    is.finite(observed_3A$NES)
  ]

  if (length(nes_values_3A)) {

    NES_LIMITS_3A <- range(nes_values_3A)

    NES_BREAKS_3A <- make_integer_breaks(
      nes_values_3A,
      n = 6,
      include_zero = TRUE
    )

    readr::write_csv(
      tibble::tibble(
        NES_min = NES_LIMITS_3A[1],
        NES_max = NES_LIMITS_3A[2],
        Legend_breaks = paste(
          NES_BREAKS_3A,
          collapse = "; "
        )
      ),
      file.path(
        out,
        "Fig3A_MITRA_NES_scale.csv"
      )
    )
  }

  # ============================================================
  # END OF FIGURE 3A
  # ============================================================

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
