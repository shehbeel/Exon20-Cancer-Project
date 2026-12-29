# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig2D"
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
  # FIGURE 2D
  # Statistically replicable respiratory chain gene remodeling
  # ============================================================
  #
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Statistical framework:
  #   1. Define all respiratory complex I-V genes.
  #   2. Retrieve original DESeq2 Wald statistics.
  #   3. Calculate directional Wald p-values.
  #   4. Correct for multiple contrasts within each model.
  #   5. Perform directional partial conjunction testing.
  #   6. Correct across all candidate respiratory chain genes.
  #   7. Annotate leading-edge recurrence.
  #   8. Retain ALL statistically qualifying genes.
  #   9. Generate publication-ready gene-level heatmap.
  #  10. Quantify the proportion of genes selected per complex.
  #
  # No fixed number of genes per complex.
  # No DESeq2 or fgsea recalculation.
  # ============================================================
  # ============================================================
  # 1. STATISTICAL PARAMETERS
  # ============================================================
  # Require evidence of a directional transcriptional response
  # in at least three experimental models.
  MIN_REPLICATING_MODELS <- 3L
  # Gene-level replicability FDR threshold
  GENE_FDR <- 0.05
  # BY accounts for arbitrary dependence among gene-level tests.
  # BH is additionally exported as a sensitivity analysis.
  FDR_METHOD <- "BY"
  # Existing pathway-level FDR threshold
  # Used for leading-edge annotation only.
  PATHWAY_FDR <- FDR
  # Expected experimental models
  EXPECTED_MODELS <- c(
    "AU565",
    "CTG-2534",
    "NCI-H1781",
    "NCI-H2170-YVMA",
    "OE19"
  )
  stopifnot(
    FDR_METHOD %in% c("BY", "BH"),
    MIN_REPLICATING_MODELS >= 1,
    GENE_FDR > 0,
    GENE_FDR < 1
  )
  # ============================================================
  # 2. PUBLICATION-READY FORMATTING
  # ============================================================
  # Figure width
  W <- 8
  # Figure height is calculated automatically below.
  MODEL_GAP <- 0.18
  COMPLEX_GAP <- 0.18
  MODULE_WIDTH <- 2.5
  GENE_WIDTH <- 2
  LABEL_GAP <- 0.30
  GENE_FONT <- 2.7
  COMPLEX_FONT <- 2.7
  MODEL_FONT <- 3
  SPECIES_FONT <- 3.5
  X_FONT <- 7.7
  LEGEND_FONT <- 8
  CAPTION_FONT <- 8
  MISSING_COLOR <- "#E5E5E5"
  # Use the existing Figure 1C color palette:
  #
  # teal   <- "#287D8E"
  # purple <- "#AA4499"
  #
  # Negative Wald = teal
  # Zero          = white
  # Positive Wald = purple
  # ============================================================
  # 3. OUTPUT FILE UTILITY
  # ============================================================
  write_2D <- function(dat, filename) {
    readr::write_csv(
      dat,
      file.path(out, paste0("Fig2D_", filename, ".csv"))
    )
  }
  # ============================================================
  # 4. DEFINE RESPIRATORY CHAIN COMPLEXES
  # ============================================================
  complex_spec <- tibble::tibble(
    Pathway = paste(
      "OXPHOS: Complex",
      c("I", "II", "III", "IV", "V")
    ),
    Complex = paste(
      "Complex",
      c("I", "II", "III", "IV", "V")
    ),
    Complex_order = seq_len(5)
  ) %>%
    dplyr::mutate(
      Key = canon(Pathway)
    )
  # ============================================================
  # 5. DEFINE COMPLETE CANDIDATE GENE UNIVERSE
  # ============================================================
  #
  # IMPORTANT:
  # Statistical testing is performed across ALL respiratory
  # complex genes, not just significant leading-edge genes.
  #
  # This avoids restricting the multiple-testing universe
  # using the observed fgsea results.
  # ============================================================
  gs_2D <- get_gmt("Human")
  missing_complex_sets <- setdiff(
    complex_spec$Key,
    names(gs_2D)
  )
  if (length(missing_complex_sets)) {
    stop(
      "Missing respiratory complex gene sets: ",
      paste(missing_complex_sets, collapse = "; ")
    )
  }
  # ------------------------------------------------------------
  # Construct complete respiratory chain gene membership
  # ------------------------------------------------------------
  complex_membership <- purrr::map_dfr(
    seq_len(nrow(complex_spec)),
    function(i) {
      genes <- unique(
        toupper(
          trimws(
            gs_2D[[complex_spec$Key[i]]]
          )
        )
      )
      genes <- genes[
        !is.na(genes) &
          nzchar(genes)
      ]
      tibble::tibble(
        Gene = genes,
        Complex = complex_spec$Complex[i],
        Complex_order = complex_spec$Complex_order[i]
      )
    }
  ) %>%
    dplyr::distinct()
  # All unique respiratory chain candidate genes
  candidate_universe <- sort(
    unique(complex_membership$Gene)
  )
  if (!length(candidate_universe)) {
    stop("No respiratory complex genes found in GMT.")
  }
  message(
    "Total unique respiratory chain candidate genes: ",
    length(candidate_universe)
  )
  # ------------------------------------------------------------
  # Number of genes per respiratory complex
  # ------------------------------------------------------------
  complex_sizes <- complex_membership %>%
    dplyr::group_by(
      Complex,
      Complex_order
    ) %>%
    dplyr::summarise(
      Total_Genes = dplyr::n_distinct(Gene),
      .groups = "drop"
    ) %>%
    dplyr::arrange(Complex_order)
  print(complex_sizes, n = Inf)
  write_2D(
    complex_membership,
    "complete_complex_gene_membership"
  )
  write_2D(
    complex_sizes,
    "complex_gene_set_sizes"
  )
  # ============================================================
  # 6. IDENTIFY ELIGIBLE HUMAN EXPERIMENTAL COMPARISONS
  # ============================================================
  #
  # Treatment versus available control comparisons only.
  #
  # Direct drug-versus-drug comparisons are excluded from
  # the primary replicability test because they answer
  # a different biological question.
  # ============================================================
  meta_2D <- meta %>%
    dplyr::filter(
      Species == "Human",
      grepl(
        "^Treatment_vs_control",
        Contrast_type
      )
    ) %>%
    dplyr::arrange(
      Model,
      Contrast_type,
      Drug,
      Time,
      Numerator,
      Denominator
    )
  if (!nrow(meta_2D)) {
    stop("No eligible human treatment comparisons.")
  }
  stopifnot(
    !anyDuplicated(meta_2D$Comparison)
  )
  # ------------------------------------------------------------
  # Experimental model inventory
  # ------------------------------------------------------------
  model_inventory <- meta_2D %>%
    dplyr::distinct(
      Comparison,
      Dataset,
      Model
    )
  experimental_models <- sort(
    unique(model_inventory$Model)
  )
  N_MODELS <- length(experimental_models)
  if (!setequal(experimental_models, EXPECTED_MODELS)) {
    stop(
      "Unexpected experimental model inventory.\n",
      "Expected: ",
      paste(EXPECTED_MODELS, collapse = ", "),
      "\nObserved: ",
      paste(experimental_models, collapse = ", ")
    )
  }
  if (MIN_REPLICATING_MODELS > N_MODELS) {
    stop(
      "Minimum replication requirement exceeds ",
      "the number of experimental models."
    )
  }
  # Avoid silently combining separate datasets with the same
  # experimental model name.
  model_dataset_check <- model_inventory %>%
    dplyr::distinct(
      Dataset,
      Model
    ) %>%
    dplyr::count(Model)
  if (any(model_dataset_check$n > 1)) {
    stop(
      "Multiple datasets found for the same model. ",
      "Define the unit of replication explicitly."
    )
  }
  # ------------------------------------------------------------
  # Number of comparisons per experimental model
  # ------------------------------------------------------------
  comparison_inventory_2D <- model_inventory %>%
    dplyr::count(
      Dataset,
      Model,
      name = "N_contrasts"
    )
  print(
    comparison_inventory_2D,
    n = Inf
  )
  write_2D(
    comparison_inventory_2D,
    "experimental_model_inventory"
  )
  message(
    "Experimental models: ",
    N_MODELS
  )
  message(
    "Eligible treatment comparisons: ",
    nrow(model_inventory)
  )
  message(
    "Minimum replicating models: ",
    MIN_REPLICATING_MODELS
  )
  # ============================================================
  # 7. RETRIEVE ORIGINAL DESEQ2 WALD STATISTICS
  # ============================================================
  #
  # Uses the original ranked gene files.
  #
  # Positive Wald statistic:
  #   Higher expression in numerator versus denominator.
  #
  # Negative Wald statistic:
  #   Lower expression in numerator versus denominator.
  #
  # Assumes standard normal-reference DESeq2 Wald tests.
  # ============================================================
  all_complex_ranks <- purrr::map_dfr(
    model_inventory$Comparison,
    function(cc) {
      message("Reading rank file: ", cc)
      read_rank(cc) %>%
        dplyr::transmute(
          Comparison = cc,
          Gene = toupper(
            trimws(Gene)
          ),
          Wald = stat
        ) %>%
        dplyr::filter(
          Gene %in% candidate_universe,
          is.finite(Wald)
        )
    }
  )
  if (!nrow(all_complex_ranks)) {
    stop(
      "No respiratory chain genes found in ranked gene files."
    )
  }
  stopifnot(
    !anyDuplicated(
      all_complex_ranks[
        c("Comparison", "Gene")
      ]
    )
  )
  write_2D(
    all_complex_ranks,
    "all_respiratory_chain_Wald_statistics"
  )
  # ============================================================
  # 8. CONSTRUCT COMPLETE GENE-BY-CONTRAST GRID
  # ============================================================
  #
  # Missing observations:
  #
  #   Wald statistic = NA
  #   Statistical p-value = 1
  #
  # Missing expression statistics are never replaced with
  # zero Wald statistics.
  # ============================================================
  gene_tests <- tidyr::expand_grid(
    Gene = candidate_universe,
    Comparison = model_inventory$Comparison
  ) %>%
    dplyr::left_join(
      all_complex_ranks,
      by = c(
        "Gene",
        "Comparison"
      )
    ) %>%
    dplyr::left_join(
      model_inventory,
      by = "Comparison"
    ) %>%
    dplyr::mutate(
      Tested = is.finite(Wald)
    )
  stopifnot(
    nrow(gene_tests) ==
      length(candidate_universe) *
      nrow(model_inventory)
  )
  # Shared statistical selection; all qualifying genes are retained.
  replication <- directional_gene_replicability(
    gene_tests, candidate_universe, N_MODELS, MIN_REPLICATING_MODELS,
    GENE_FDR, FDR_METHOD, write_results = write_2D)
  gene_tests <- replication$gene_tests
  model_gene_tests <- replication$model_gene_tests
  gene_replicability <- replication$gene_replicability
  directional_tests <- replication$directional_tests
  directional_annotation <- replication$directional_annotation
  # ============================================================
  # 14. EXTRACT SIGNIFICANT RESPIRATORY COMPLEX FGSEA RESULTS
  # ============================================================
  #
  # Leading-edge analysis is used only AFTER formal
  # gene-level statistical testing.
  #
  # It provides mechanistic context and does not determine
  # the primary statistical testing universe.
  # ============================================================
  complex_fgsea <- hresp %>%
    dplyr::filter(
      Key %in% complex_spec$Key,
      Comparison %in% meta_2D$Comparison
    ) %>%
    dplyr::left_join(
      dplyr::select(
        complex_spec,
        Key,
        Complex,
        Complex_order
      ),
      by = "Key"
    )
  stopifnot(
    !anyDuplicated(
      complex_fgsea[
        c("Comparison", "Key")
      ]
    )
  )
  # ------------------------------------------------------------
  # Pathway-level coverage
  # ------------------------------------------------------------
  complex_coverage <- complex_fgsea %>%
    dplyr::group_by(
      Complex,
      Complex_order
    ) %>%
    dplyr::summarise(
      Tested = dplyr::n_distinct(
        Comparison
      ),
      Significant = dplyr::n_distinct(
        Comparison[Q < PATHWAY_FDR]
      ),
      Significant_down = dplyr::n_distinct(
        Comparison[Q < PATHWAY_FDR & NES < 0]
      ),
      Significant_up = dplyr::n_distinct(
        Comparison[Q < PATHWAY_FDR & NES > 0]
      ),
      .groups = "drop"
    )
  complex_coverage <- complex_spec %>%
    dplyr::select(
      Complex,
      Complex_order
    ) %>%
    dplyr::left_join(
      complex_coverage,
      by = c(
        "Complex",
        "Complex_order"
      )
    ) %>%
    dplyr::mutate(
      dplyr::across(
        c(
          Tested,
          Significant,
          Significant_down,
          Significant_up
        ),
        ~dplyr::coalesce(.x, 0L)
      )
    )
  write_2D(
    complex_coverage,
    "complex_fgsea_coverage"
  )
  # ============================================================
  # 15. EXTRACT LEADING-EDGE GENES
  # ============================================================
  le2D <- complex_fgsea %>%
    dplyr::filter(
      is.finite(Q),
      Q < PATHWAY_FDR
    ) %>%
    dplyr::select(
      Comparison,
      Model,
      Complex,
      Complex_order,
      NES,
      leadingEdge
    ) %>%
    tidyr::separate_rows(
      leadingEdge,
      sep = ";\\s*"
    ) %>%
    dplyr::mutate(
      Gene = toupper(
        trimws(leadingEdge)
      )
    ) %>%
    dplyr::filter(
      !is.na(Gene),
      nzchar(Gene),
      !Gene %in% c("NA", "NULL")
    ) %>%
    dplyr::semi_join(
      complex_membership,
      by = c(
        "Gene",
        "Complex",
        "Complex_order"
      )
    ) %>%
    dplyr::distinct(
      Comparison,
      Complex,
      Gene,
      .keep_all = TRUE
    )
  if (!nrow(le2D)) {
    warning(
      "No significant leading-edge genes identified. ",
      "Formal gene-level replicability testing remains valid."
    )
  }
  write_2D(
    le2D,
    "significant_pathway_leading_edges"
  )
  # ============================================================
  # 16. QUANTIFY LEADING-EDGE RECURRENCE
  # ============================================================
  gene_frequency <- le2D %>%
    dplyr::group_by(
      Complex,
      Complex_order,
      Gene
    ) %>%
    dplyr::summarise(
      # Number of significant pathway comparisons
      # containing this gene in the leading edge.
      Hits = dplyr::n_distinct(
        Comparison
      ),
      # Number of distinct experimental models
      Models = dplyr::n_distinct(
        Model
      ),
      Down_hits = dplyr::n_distinct(
        Comparison[NES < 0]
      ),
      Up_hits = dplyr::n_distinct(
        Comparison[NES > 0]
      ),
      Down_models = dplyr::n_distinct(
        Model[NES < 0]
      ),
      Up_models = dplyr::n_distinct(
        Model[NES > 0]
      ),
      .groups = "drop"
    ) %>%
    dplyr::left_join(
      complex_coverage,
      by = c(
        "Complex",
        "Complex_order"
      )
    ) %>%
    dplyr::mutate(
      Leading_edge_fraction = dplyr::if_else(
        Significant > 0,
        Hits / pmax(Significant, 1),
        NA_real_
      )
    )
  write_2D(
    gene_frequency,
    "all_leading_edge_gene_frequencies"
  )
  # ============================================================
  # 17. INTEGRATE STATISTICAL AND LEADING-EDGE EVIDENCE
  # ============================================================
  all_gene_annotations <- complex_membership %>%
    dplyr::left_join(
      gene_replicability,
      by = "Gene"
    ) %>%
    dplyr::left_join(
      gene_frequency,
      by = c(
        "Gene",
        "Complex",
        "Complex_order"
      )
    ) %>%
    dplyr::mutate(
      dplyr::across(
        c(
          Hits,
          Models,
          Down_hits,
          Up_hits,
          Down_models,
          Up_models
        ),
        ~dplyr::coalesce(.x, 0L)
      ),
      Leading_edge_fraction = dplyr::coalesce(
        Leading_edge_fraction,
        0
      ),
      Leading_edge_support = Hits > 0,
      # Directionally concordant leading-edge support
      Directional_LE_hits = dplyr::case_when(
        Preferred_direction == "Down" ~ Down_hits,
        Preferred_direction == "Up" ~ Up_hits,
        TRUE ~ 0L
      ),
      Directional_LE_models = dplyr::case_when(
        Preferred_direction == "Down" ~ Down_models,
        Preferred_direction == "Up" ~ Up_models,
        TRUE ~ 0L
      ),
      Directional_LE_fraction = dplyr::if_else(
        Hits > 0,
        Directional_LE_hits / pmax(Hits, 1),
        NA_real_
      ),
      Directional_LE_support =
        Directional_LE_hits > 0
    )
  write_2D(
    all_gene_annotations,
    "ALL_gene_statistical_and_LE_annotations"
  )
  # ============================================================
  # 18. STATISTICALLY SELECT RESPIRATORY CHAIN GENES
  # ============================================================
  #
  # IMPORTANT:
  #
  # There is NO top-N gene selection.
  #
  # Every gene satisfying the primary replicability FDR
  # threshold is retained.
  #
  # Genes belonging to multiple complexes are displayed
  # once and assigned to the complex with strongest
  # directionally concordant leading-edge support.
  #
  # Full multiple-complex membership is preserved in
  # the exported annotation tables.
  # ============================================================
  selected_genes <- all_gene_annotations %>%
    dplyr::filter(
      Selected
    ) %>%
    dplyr::arrange(
      Gene,
      dplyr::desc(Directional_LE_models),
      dplyr::desc(Directional_LE_hits),
      dplyr::desc(Hits),
      dplyr::desc(Leading_edge_fraction),
      Complex_order
    ) %>%
    # Each selected gene is displayed only once.
    dplyr::distinct(
      Gene,
      .keep_all = TRUE
    ) %>%
    dplyr::arrange(
      Complex_order,
      Preferred_direction,
      Q_replication,
      P_replication,
      Gene
    )
  write_2D(
    selected_genes,
    "selected_replicable_genes"
  )
  # ------------------------------------------------------------
  # Optional leading-edge supported subset
  # ------------------------------------------------------------
  #
  # Exported separately for mechanistic interpretation.
  #
  # Not independently FDR-controlled as a subset.
  # ------------------------------------------------------------
  selected_LE_genes <- selected_genes %>%
    dplyr::filter(
      Directional_LE_support
    )
  write_2D(
    selected_LE_genes,
    "replicable_leading_edge_genes"
  )
  # ============================================================
  # 19. SUMMARIZE STATISTICAL SELECTION PER COMPLEX
  # ============================================================
  #
  # Membership-based counts include a gene in every
  # complex to which it belongs.
  #
  # Displayed_Genes counts unique heatmap assignments.
  # ============================================================
  complex_selection_summary <- all_gene_annotations %>%
    dplyr::group_by(
      Complex,
      Complex_order
    ) %>%
    dplyr::summarise(
      Total_Genes = dplyr::n_distinct(Gene),
      Tested_Genes = sum(
        N_models_tested >= MIN_REPLICATING_MODELS
      ),
      Selected_Genes = sum(
        Selected
      ),
      Selected_Down = sum(
        Selected &
          Preferred_direction == "Down"
      ),
      Selected_Up = sum(
        Selected &
          Preferred_direction == "Up"
      ),
      Selected_Tied = sum(
        Selected &
          Preferred_direction == "Tied"
      ),
      Selected_LE_Supported = sum(
        Selected &
          Directional_LE_support
      ),
      Selected_BY = sum(
        Selected_BY
      ),
      Selected_BH = sum(
        Selected_BH
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      # Fraction of complete GMT membership selected
      Selected_Fraction =
        Selected_Genes / Total_Genes,
      Selected_Percent =
        100 * Selected_Fraction,
      # Fraction among genes with sufficient testing coverage
      Selected_Fraction_Tested = dplyr::if_else(
        Tested_Genes > 0,
        Selected_Genes / pmax(Tested_Genes, 1),
        NA_real_
      ),
      Gene_Testing_Coverage =
        Tested_Genes / Total_Genes
    ) %>%
    dplyr::left_join(
      selected_genes %>%
        dplyr::count(
          Complex,
          Complex_order,
          name = "Displayed_Genes"
        ),
      by = c(
        "Complex",
        "Complex_order"
      )
    ) %>%
    dplyr::mutate(
      Displayed_Genes = dplyr::coalesce(
        Displayed_Genes,
        0L
      )
    ) %>%
    dplyr::arrange(
      Complex_order
    )
  print(
    complex_selection_summary,
    n = Inf,
    width = Inf
  )
  write_2D(
    complex_selection_summary,
    "complex_selection_summary"
  )
  # ============================================================
  # 20. OVERALL STATISTICAL SELECTION SUMMARY
  # ============================================================
  selection_summary_2D <- tibble::tibble(
    Candidate_Genes = length(candidate_universe),
    Genes_tested_in_required_models = sum(
      gene_replicability$N_models_tested >=
        MIN_REPLICATING_MODELS
    ),
    Selected_Primary = nrow(selected_genes),
    Selected_BY = sum(
      gene_replicability$Selected_BY
    ),
    Selected_BH = sum(
      gene_replicability$Selected_BH
    ),
    Selected_LE_Supported = nrow(selected_LE_genes),
    Selected_Down = sum(
      selected_genes$Preferred_direction == "Down"
    ),
    Selected_Up = sum(
      selected_genes$Preferred_direction == "Up"
    ),
    Selected_Tied = sum(
      selected_genes$Preferred_direction == "Tied"
    ),
    N_Models = N_MODELS,
    N_Contrasts = nrow(meta_2D),
    Required_Replicating_Models = MIN_REPLICATING_MODELS,
    Gene_FDR = GENE_FDR,
    FDR_Method = FDR_METHOD
  )
  print(
    selection_summary_2D,
    width = Inf
  )
  write_2D(
    selection_summary_2D,
    "overall_statistical_summary"
  )
  # ============================================================
  # 21. FIGURE 2D: GENE-LEVEL HEATMAP
  # ============================================================
  #
  # Generate the heatmap only if at least one gene meets
  # the predefined statistical criteria.
  #
  # Do not automatically relax the FDR or replication
  # threshold to force a populated heatmap.
  # ============================================================
  if (nrow(selected_genes) > 0) {
    # ==========================================================
    # A. AUTOMATIC FIGURE HEIGHT
    # ==========================================================
    H <- max(
      4.0,
      2.2 + 0.19 * nrow(selected_genes)
    )
    message(
      "Selected genes: ",
      nrow(selected_genes),
      "; heatmap height: ",
      round(H, 2),
      " inches"
    )
    # ==========================================================
    # B. ABBREVIATED COMPARISON LABELS
    # ==========================================================
    compact_2D <- function(x) {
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
    # ==========================================================
    # C. COLUMN ORDERING AND POSITIONS
    # ==========================================================
    column_meta_2D <- meta_2D %>%
      dplyr::mutate(
        Short_label = paste0(
          compact_2D(Numerator),
          " / ",
          compact_2D(Denominator),
          dplyr::if_else(
            Unmatched,
            "\u2020",
            ""
          )
        )
      ) %>%
      dplyr::group_by(Model) %>%
      dplyr::mutate(
        Short_label = if (
          anyDuplicated(Short_label)
        ) {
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
        Model,
        Contrast_type,
        Drug,
        Time,
        Numerator,
        Denominator
      ) %>%
      dplyr::mutate(
        Gap = dplyr::if_else(
          Model != dplyr::lag(
            Model,
            default = dplyr::first(Model)
          ),
          MODEL_GAP,
          0
        ),
        X = dplyr::row_number() +
          cumsum(Gap)
      )
    # ==========================================================
    # D. GENE ROW ORDERING AND POSITIONS
    # ==========================================================
    row_meta_2D <- selected_genes %>%
      dplyr::mutate(
        Gap = dplyr::if_else(
          Complex != dplyr::lag(
            Complex,
            default = dplyr::first(Complex)
          ),
          COMPLEX_GAP,
          0
        ),
        Y0 = dplyr::row_number() +
          cumsum(Gap),
        Y = max(Y0) + 1 - Y0
      )
    stopifnot(
      !anyDuplicated(row_meta_2D$Gene),
      !anyDuplicated(column_meta_2D$Comparison)
    )
    # ==========================================================
    # E. COMPLETE GENE-BY-COMPARISON MATRIX
    # ==========================================================
    #
    # Reuse the rank files already loaded in Section 7.
    # Avoid reading every rank file a second time.
    # ==========================================================
    rank_data_2D <- all_complex_ranks %>%
      dplyr::filter(
        Gene %in% selected_genes$Gene
      )
    z2D <- tidyr::expand_grid(
      Comparison = column_meta_2D$Comparison,
      Gene = row_meta_2D$Gene
    ) %>%
      dplyr::left_join(
        rank_data_2D,
        by = c(
          "Comparison",
          "Gene"
        )
      ) %>%
      dplyr::left_join(
        column_meta_2D,
        by = "Comparison"
      ) %>%
      dplyr::left_join(
        row_meta_2D,
        by = "Gene"
      )
    if (!any(is.finite(z2D$Wald))) {
      stop(
        "No finite selected-gene Wald statistics."
      )
    }
  # ==========================================================
  # F. DYNAMIC WALD STATISTIC COLOR SCALE
  # ==========================================================
  # Use actual observed minimum and maximum Wald statistics.
  # No forced symmetric limits.
  # Maximum of five integer legend labels.
  # ==========================================================
  wald_values <- z2D$Wald[is.finite(z2D$Wald)]
  stopifnot(length(wald_values) > 0)
  # Actual observed Wald statistic range
  WALD_MIN <- min(wald_values)
  WALD_MAX <- max(wald_values)
  WALD_LIMITS <- c(WALD_MIN, WALD_MAX)
  # Prevent a zero-width color scale
  if (WALD_MIN == WALD_MAX) {
    stop("Wald statistic range has zero width.")
  }
  # All possible integer breaks within observed range
  WALD_INTEGER_BREAKS <- if (
    ceiling(WALD_MIN) <= floor(WALD_MAX)
  ) {
    seq.int(
      from = ceiling(WALD_MIN),
      to = floor(WALD_MAX)
    )
  } else {
    numeric(0)
  }
  # Select five approximately evenly spaced integer breaks
  WALD_BREAKS <- if (length(WALD_INTEGER_BREAKS) > 5) {
    WALD_INTEGER_BREAKS[
      round(seq(
        from = 1,
        to = length(WALD_INTEGER_BREAKS),
        length.out = 5
      ))
    ]
  } else {
    WALD_INTEGER_BREAKS
  }
  # Include zero when it falls within the observed range
  if (
    0 %in% WALD_INTEGER_BREAKS &&
    !0 %in% WALD_BREAKS &&
    length(WALD_BREAKS) > 2
  ) {
    interior <- seq.int(2, length(WALD_BREAKS) - 1)
    closest <- interior[
      which.min(abs(WALD_BREAKS[interior]))
    ]
    WALD_BREAKS[closest] <- 0
  }
  WALD_BREAKS <- sort(unique(WALD_BREAKS))
  # Print actual range and legend breaks
  message(
    "Observed Wald statistic range: ",
    round(WALD_MIN, 3),
    " to ",
    round(WALD_MAX, 3)
  )
  message(
    "Wald legend breaks: ",
    paste(WALD_BREAKS, collapse = ", ")
  )
    # ==========================================================
    # G. HEATMAP BOUNDARIES
    # ==========================================================
    xleft <- min(
      column_meta_2D$X
    ) - 0.5
    xright <- max(
      column_meta_2D$X
    ) + 0.5
    ytop <- max(
      row_meta_2D$Y
    ) + 0.5
    ybottom <- min(
      row_meta_2D$Y
    ) - 0.5
    module_x <- xleft -
      MODULE_WIDTH -
      GENE_WIDTH -
      LABEL_GAP
    gene_x <- module_x +
      MODULE_WIDTH +
      LABEL_GAP
    # ==========================================================
    # H. RESPIRATORY COMPLEX ANNOTATION BLOCKS
    # ==========================================================
    complex_headers <- row_meta_2D %>%
      dplyr::group_by(
        Complex,
        Complex_order
      ) %>%
      dplyr::summarise(
        Ymin = min(Y) - 0.48,
        Ymax = max(Y) + 0.48,
        Ymid = mean(
          c(Ymin, Ymax)
        ),
        N_genes = dplyr::n(),
        .groups = "drop"
      )
    # ==========================================================
    # I. EXPERIMENTAL MODEL HEADINGS
    # ==========================================================
    model_headers_2D <- column_meta_2D %>%
      dplyr::group_by(Model) %>%
      dplyr::summarise(
        xmin = min(X) - 0.5,
        xmax = max(X) + 0.5,
        Xmid = mean(
          c(xmin, xmax)
        ),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        Model_display = dplyr::case_when(
          Model == "CTG-2534" ~
            "CTG-\n2534",
          TRUE ~
            as.character(Model)
        )
      )
    # ==========================================================
    # J. PUBLICATION-READY FIGURE CAPTION
    # ==========================================================
    figure_caption_2D <- stringr::str_wrap(
      paste0(
        "Genes selected by directional partial conjunction ",
        "testing across at least ",
        MIN_REPLICATING_MODELS,
        " of ",
        N_MODELS,
        " experimental models; ",
        FDR_METHOD,
        "-adjusted q < ",
        GENE_FDR,
        ". Tiles show original DESeq2 Wald statistics. ",
        "\u2020 unmatched control time; gray = unavailable."
      ),
      width = floor(W * 12)
    )
    # ==========================================================
    # K. GENERATE PUBLICATION-READY HEATMAP
    # ==========================================================
    p2D <- ggplot() +
      # --------------------------------------------------------
    # Gene-level Wald statistic tiles
    # --------------------------------------------------------
    geom_tile(
      data = z2D,
      aes(
        x = X,
        y = Y,
        fill = Wald
      ),
      width = 1,
      height = 1,
      colour = "white",
      linewidth = 0.12
    ) +
      # --------------------------------------------------------
    # Respiratory complex annotation blocks
    # --------------------------------------------------------
    geom_rect(
      data = complex_headers,
      aes(
        xmin = module_x,
        xmax = module_x + MODULE_WIDTH,
        ymin = Ymin,
        ymax = Ymax
      ),
      fill = "#F1F3F5",
      colour = NA
    ) +
      # --------------------------------------------------------
    # Respiratory complex labels
    # --------------------------------------------------------
    geom_text(
      data = complex_headers,
      aes(
        x = module_x + 0.15,
        y = Ymid,
        label = Complex
      ),
      hjust = 0,
      size = COMPLEX_FONT,
      fontface = "bold",
      colour = "#303B45"
    ) +
      # --------------------------------------------------------
    # Human gene symbols
    # --------------------------------------------------------
    geom_text(
      data = row_meta_2D,
      aes(
        x = gene_x,
        y = Y,
        label = Gene
      ),
      hjust = 0,
      size = GENE_FONT,
      fontface = "italic",
      colour = "#20252A"
    ) +
      # --------------------------------------------------------
    # Thin horizontal rules below model names
    # --------------------------------------------------------
    geom_segment(
      data = model_headers_2D,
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
    # Experimental model headings
    # --------------------------------------------------------
    geom_text(
      data = model_headers_2D,
      aes(
        x = Xmid,
        label = Model_display
      ),
      y = ytop + 0.78,
      size = MODEL_FONT,
      fontface = "bold",
      lineheight = 0.85,
      colour = "#20252A"
    ) +
      # --------------------------------------------------------
    # Species annotation bar
    # --------------------------------------------------------
    annotate(
      "segment",
      x = xleft,
      xend = xright,
      y = ytop + 1.48,
      yend = ytop + 1.48,
      colour = unname(
        species_colors["Human"]
      ),
      linewidth = 1.15
    ) +
      # --------------------------------------------------------
    # Species heading
    # --------------------------------------------------------
    annotate(
      "text",
      x = mean(
        c(xleft, xright)
      ),
      y = ytop + 2.08,
      label = "Human",
      size = SPECIES_FONT,
      fontface = "bold",
      colour = "#20252A"
    ) +
      # --------------------------------------------------------
    # Wald statistic color palette
    # --------------------------------------------------------
    scale_fill_gradient2(
      low = blue,
      mid = white,
      high = red,
      midpoint = 0,
      limits = WALD_LIMITS,
      breaks = WALD_BREAKS,
      labels = scales::label_number(
        accuracy = 1
      ),
      na.value = MISSING_COLOR,
      name = "Wald statistic"
    ) +
      # --------------------------------------------------------
    # X-axis comparison labels
    # --------------------------------------------------------
    scale_x_continuous(
      breaks = column_meta_2D$X,
      labels = column_meta_2D$Short_label,
      limits = c(
        module_x - 0.25,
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
    # Horizontal color bar
    # --------------------------------------------------------
    guides(
      fill = guide_colorbar(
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
      # --------------------------------------------------------
    # Shared manuscript theme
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
          size = X_FONT,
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
          size = LEGEND_FONT + 1,
          face = "bold"
        ),
        legend.text = element_text(
          size = LEGEND_FONT
        ),
        legend.margin = margin(
          0, 0, 0, 0
        ),
        plot.caption = element_text(
          size = CAPTION_FONT,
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
        title = NULL,
        subtitle = NULL,
        x = NULL,
        y = NULL,
        caption = figure_caption_2D
      )
    # ==========================================================
    # L. SAVE COMPLETE GENE-LEVEL HEATMAP
    # ==========================================================
    save_panel(
      p2D,
      "Fig2D_respiratory_chain_replicable_genes",
      z2D,
      w = W,
      h = H
    )
    write_2D(
      column_meta_2D,
      "comparison_labels"
    )
    write_2D(
      row_meta_2D,
      "gene_labels"
    )
    write_2D(
      tibble::tibble(
        Wald_observed_min = min(
          z2D$Wald,
          na.rm = TRUE
        ),
        Wald_observed_max = max(
          z2D$Wald,
          na.rm = TRUE
        ),
        Wald_scale_min = WALD_LIMITS[1],
        Wald_scale_max = WALD_LIMITS[2],
        Legend_breaks = paste(
          WALD_BREAKS,
          collapse = "; "
        )
      ),
      "Wald_scale"
    )
    preview_plot(p2D)
  } else {
    skip(
      "Fig2D_respiratory_chain_replicable_genes",
      paste0(
        "No genes met the predefined replicability criteria: ",
        FDR_METHOD,
        " q < ",
        GENE_FDR,
        "; at least ",
        MIN_REPLICATING_MODELS,
        " of ",
        N_MODELS,
        " models."
      )
    )
    warning(
      "No genes met the primary statistical selection threshold. ",
      "The full statistical results have been exported. ",
      "Do not automatically relax the threshold."
    )
  }
  # Save the selection inputs for the independent Figure 2E plotting script.
  # Use the full complex membership summary, not heatmap-only assignments.
  saveRDS(list(
    complex_selection_summary = complex_selection_summary,
    complex_spec = complex_spec,
    FDR_METHOD = FDR_METHOD,
    GENE_FDR = GENE_FDR,
    MIN_REPLICATING_MODELS = MIN_REPLICATING_MODELS
  ), file = file.path(results_dir, "Fig2E_selection_inputs.rds"))
  # ============================================================
  # 23. REPLICATION REQUIREMENT SENSITIVITY ANALYSIS
  # ============================================================
  #
  # Evaluate alternative replication requirements without
  # changing the primary gene-selection threshold.
  #
  # Results are exported only.
  # ============================================================
  replication_sensitivity_2D <- purrr::map_dfr(
    seq.int(2L, N_MODELS),
    function(r) {
      model_gene_tests %>%
        dplyr::group_by(Gene) %>%
        dplyr::summarise(
          N_models_tested = sum(
            N_tested > 0
          ),
          P_up = partial_conjunction(
            P_model_up,
            r = r
          ),
          P_down = partial_conjunction(
            P_model_down,
            r = r
          ),
          .groups = "drop"
        ) %>%
        dplyr::mutate(
          Required_models = r,
          P_replication = pmin(
            1,
            2 * pmin(
              P_up,
              P_down
            )
          ),
          Q_BY = stats::p.adjust(
            P_replication,
            method = "BY"
          ),
          Q_BH = stats::p.adjust(
            P_replication,
            method = "BH"
          ),
          Selected_BY =
            Q_BY < GENE_FDR &
            N_models_tested >= r,
          Selected_BH =
            Q_BH < GENE_FDR &
            N_models_tested >= r
        )
    }
  )
  write_2D(
    replication_sensitivity_2D,
    "replication_sensitivity_ALL"
  )
  # ------------------------------------------------------------
  # Summarize sensitivity analyses
  # ------------------------------------------------------------
  sensitivity_summary_2D <- replication_sensitivity_2D %>%
    dplyr::group_by(
      Required_models
    ) %>%
    dplyr::summarise(
      Eligible_Genes = sum(
        N_models_tested >= dplyr::first(Required_models)
      ),
      Selected_BY = sum(
        Selected_BY
      ),
      Selected_BH = sum(
        Selected_BH
      ),
      .groups = "drop"
    )
  write_2D(
    sensitivity_summary_2D,
    "replication_sensitivity_summary"
  )
  print(
    sensitivity_summary_2D,
    n = Inf,
    width = Inf
  )
  # ============================================================
  # 24. FINAL ANALYSIS REPORT
  # ============================================================
  message(
    "\n=================================================="
  )
  message(
    "FIGURE 2D ANALYSIS COMPLETE"
  )
  message(
    "=================================================="
  )
  message(
    "Candidate respiratory chain genes: ",
    length(candidate_universe)
  )
  message(
    "Experimental models: ",
    N_MODELS
  )
  message(
    "Treatment comparisons: ",
    nrow(meta_2D)
  )
  message(
    "Required replicating models: ",
    MIN_REPLICATING_MODELS,
    " / ",
    N_MODELS
  )
  message(
    "Primary FDR method: ",
    FDR_METHOD
  )
  message(
    "Gene-level FDR threshold: ",
    GENE_FDR
  )
  message(
    "Statistically selected genes: ",
    nrow(selected_genes)
  )
  message(
    "Genes with directional leading-edge support: ",
    nrow(selected_LE_genes)
  )
  message(
    "BY-selected genes: ",
    sum(gene_replicability$Selected_BY)
  )
  message(
    "BH-selected genes: ",
    sum(gene_replicability$Selected_BH)
  )
  message(
    "Output directory: ", out
  )
  message(
    "==================================================\n"
  )
  # ============================================================
  # END OF FIGURE 2D
  # ============================================================

  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
