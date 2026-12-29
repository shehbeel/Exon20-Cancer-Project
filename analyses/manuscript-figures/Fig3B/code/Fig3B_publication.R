# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig3B"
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
  # FIGURE 3B
  # Statistically replicable MITRA gene remodeling
  # ============================================================
  #
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Statistical framework:
  #   1. Define all MITRA module genes.
  #   2. Retrieve original DESeq2 Wald statistics.
  #   3. Calculate directional Wald p-values.
  #   4. Correct for multiple contrasts within each model.
  #   5. Perform directional partial conjunction testing.
  #   6. Correct across all candidate MITRA genes.
  #   7. Annotate leading-edge recurrence.
  #   8. Retain ALL statistically qualifying genes.
  #   9. Generate publication-ready gene-level heatmap.
  #  10. Quantify the proportion of genes selected per module.
  #
  # No fixed number of genes per module.
  # No DESeq2 or fgsea recalculation. Adapted from Fig2D_publication_v2.R.
  # ============================================================

  # Shared dependencies are loaded automatically by the panel entry point.
  # The primary gene-level MITRA analysis is defined below.
  # The old Fig2D code is not required at runtime. Output filenames start Fig3B_.
  # Assumes normal-reference DESeq2 Wald tests, as in the supplied Fig2D code.
  run_fig3B <- function(MIN_REPLICATING_MODELS = 3L,
                        GENE_FDR = 0.05,
                        FDR_METHOD = "BY") {
    required_functions <- c("canon", "get_gmt", "read_rank", "save_panel", "skip")
    required_objects <- c("meta", "hresp", "FDR", "out", "base_theme", "teal", "purple", "species_colors")
    for (nm in required_functions) {
      if (!exists(nm, mode = "function", inherits = TRUE)) stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    for (nm in required_objects) {
      if (!exists(nm, inherits = TRUE)) stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    if (!is.numeric(MIN_REPLICATING_MODELS) || length(MIN_REPLICATING_MODELS) != 1L ||
        !is.finite(MIN_REPLICATING_MODELS) || MIN_REPLICATING_MODELS != floor(MIN_REPLICATING_MODELS)) {
      stop("MIN_REPLICATING_MODELS must be one integer.")
    }
    # ============================================================
    # 1. STATISTICAL PARAMETERS
    # ============================================================
    # Require evidence of a directional transcriptional response
    # in at least three experimental models.
    # Gene-level replicability FDR threshold
    # BY accounts for arbitrary dependence among gene-level tests.
    # BH is additionally exported as a sensitivity analysis.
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
    W <- 10.5
    # Figure height is calculated automatically below.
    MODEL_GAP <- 0.18
    BIOLOGY_GAP <- 0.18
    MODULE_WIDTH <- 3.1
    GENE_WIDTH <- 2
    LABEL_GAP <- 0.15
    GENE_FONT <- 3
    BIOLOGY_FONT <- 3.5
    MODEL_FONT <- 3
    SPECIES_FONT <- 3.8
    X_FONT <- 8.2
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
    write_3B <- function(dat, filename) {
      readr::write_csv(
        dat,
        file.path(out, paste0("Fig3B_", filename, ".csv"))
      )
    }
    # ============================================================
    # 4-5. FIGURE 3A MECHANISTIC PATHWAYS AND COMPLETE GENE UNIVERSE
    # ============================================================
    # Same 11 specific pathways as integrated Fig3A. No global OXPHOS,
    # parent translation or parent protein-import sets.
    mitra_spec_3B <- tibble::tribble(
      ~Pathway, ~Biology, ~Biology_order,
      "OXPHOS: MT-Ribosome Subunits: Small", "Mitochondrial translation", 1L,
      "OXPHOS: MT-Ribosome Subunits: Large", "Mitochondrial translation", 1L,
      "OXPHOS: MT-Ribosome: Biogenesis/Assembly", "Mitochondrial translation", 1L,
      "Cyto-Ribosome: Subunits: 40S", "Cytosolic translation", 2L,
      "Cyto-Ribosome: Subunits: 60S", "Cytosolic translation", 2L,
      "Cyto-Ribosome: Biogenesis: 40S", "Cytosolic translation", 2L,
      "Cyto-Ribosome: Biogenesis: 60S", "Cytosolic translation", 2L,
      "Cytosolic Protein Import: Tomm", "Mitochondrial protein import", 3L,
      "Cytosolic Protein Import: Timm", "Mitochondrial protein import", 3L,
      "Cytosolic Protein Import: Pre-sequence Cleavage", "Mitochondrial protein import", 3L,
      "Cytosolic Protein Import: Thioprotein Import", "Mitochondrial protein import", 3L
    ) %>% dplyr::mutate(Key = canon(Pathway))
    stopifnot(!anyDuplicated(mitra_spec_3B$Key))
    module_inventory_3B <- mitra_spec_3B %>%
      dplyr::distinct(Biology, Biology_order) %>% dplyr::arrange(Biology_order)
    # All GMT genes enter the statistical family, regardless of pathway significance.
    gs_3B <- get_gmt("Human")
    missing_mitra_sets <- setdiff(mitra_spec_3B$Key, names(gs_3B))
    if (length(missing_mitra_sets)) {
      stop("Missing MITRA GMT pathways: ", paste(missing_mitra_sets, collapse = "; "))
    }
    pathway_membership <- purrr::map_dfr(seq_len(nrow(mitra_spec_3B)), function(i) {
      genes <- unique(toupper(trimws(gs_3B[[mitra_spec_3B$Key[i]]])))
      genes <- genes[!is.na(genes) & nzchar(genes)]
      if (!length(genes)) stop("Empty GMT pathway: ", mitra_spec_3B$Pathway[i])
      tibble::tibble(Gene = genes, Key = mitra_spec_3B$Key[i],
                     Pathway = mitra_spec_3B$Pathway[i],
                     Biology = mitra_spec_3B$Biology[i],
                     Biology_order = mitra_spec_3B$Biology_order[i])
    }) %>% dplyr::distinct()
    # A gene can belong to several pathways, but counts once per biological module.
    module_membership <- pathway_membership %>%
      dplyr::distinct(Gene, Biology, Biology_order)
    candidate_universe <- sort(unique(module_membership$Gene))
    stopifnot(length(candidate_universe) > 0)
    module_sizes <- module_membership %>%
      dplyr::count(Biology, Biology_order, name = "Total_Genes") %>%
      dplyr::arrange(Biology_order)
    # Audit overlapping membership. Multiple modules are retained in exported tables.
    module_membership_audit <- module_membership %>%
      dplyr::group_by(Gene) %>%
      dplyr::summarise(N_modules = dplyr::n_distinct(Biology),
                       All_modules = paste(unique(Biology), collapse = "; "),
                       .groups = "drop")
    # Audit overlap with Fig2D's respiratory gene universe; do not exclude genes
    # post hoc or alter the prespecified MITRA statistical family.
    respiratory_keys <- canon(paste("OXPHOS: Complex", c("I", "II", "III", "IV", "V")))
    respiratory_gmt_available <- all(respiratory_keys %in% names(gs_3B))
    respiratory_genes <- if (respiratory_gmt_available) {
      unique(toupper(trimws(unlist(gs_3B[respiratory_keys], use.names = FALSE))))
    } else character(0)
    module_membership_audit <- module_membership_audit %>%
      dplyr::mutate(In_Fig2D_candidate_universe = if (respiratory_gmt_available) {
        Gene %in% respiratory_genes
      } else NA)
    write_3B(mitra_spec_3B, "pathway_specification")
    write_3B(pathway_membership, "complete_pathway_gene_membership")
    write_3B(module_membership, "complete_module_gene_membership")
    write_3B(module_membership_audit, "gene_module_membership_audit")
    write_3B(module_sizes, "module_gene_set_sizes")
    print(module_sizes, n = Inf)
    message("Total unique MITRA candidate genes: ", length(candidate_universe))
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
    meta_3B <- meta %>%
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
    if (!nrow(meta_3B)) {
      stop("No eligible human treatment comparisons.")
    }
    stopifnot(
      !anyDuplicated(meta_3B$Comparison)
    )
    # ------------------------------------------------------------
    # Experimental model inventory
    # ------------------------------------------------------------
    model_inventory <- meta_3B %>%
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
    comparison_inventory_3B <- model_inventory %>%
      dplyr::count(
        Dataset,
        Model,
        name = "N_contrasts"
      )
    print(
      comparison_inventory_3B,
      n = Inf
    )
    write_3B(
      comparison_inventory_3B,
      "experimental_model_inventory"
    )
    message(
      "Experimental models: ",
      N_MODELS
    )
    message("Eligible treatment comparisons: ", nrow(model_inventory))
    if (nrow(model_inventory) != 20L) {
      warning("Expected 20 human treatment contrasts; found ", nrow(model_inventory),
              ". Inspect the exported comparison inventory.")
    }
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
    all_mitra_ranks <- purrr::map_dfr(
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
    if (!nrow(all_mitra_ranks)) {
      stop(
        "No MITRA genes found in ranked gene files."
      )
    }
    stopifnot(
      !anyDuplicated(
        all_mitra_ranks[
          c("Comparison", "Gene")
        ]
      )
    )
    write_3B(
      all_mitra_ranks,
      "all_MITRA_Wald_statistics"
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
        all_mitra_ranks,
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
      GENE_FDR, FDR_METHOD, write_results = write_3B)
    gene_tests <- replication$gene_tests
    model_gene_tests <- replication$model_gene_tests
    gene_replicability <- replication$gene_replicability
    directional_tests <- replication$directional_tests
    directional_annotation <- replication$directional_annotation
    # ============================================================
    # 14-17. PATHWAY COVERAGE, LEADING-EDGE RECURRENCE AND ANNOTATION
    # ============================================================
    # LE evidence is annotation only, not a filter on the primary gene tests.
    # Each gene counts once per comparison within a module, even when several
    # overlapping pathways include it. Up/down hits can both occur in a contrast
    # if significant pathways in the same module have opposite NES directions.
    mitra_fgsea <- hresp %>%
      dplyr::filter(Key %in% mitra_spec_3B$Key,
                    Comparison %in% meta_3B$Comparison) %>%
      dplyr::left_join(dplyr::select(mitra_spec_3B, Key, Biology, Biology_order), by = "Key")
    stopifnot(!anyDuplicated(mitra_fgsea[c("Comparison", "Key")]))
    # Pathway-specific coverage includes untested sets and all intended comparisons.
    pathway_coverage_3B <- tidyr::expand_grid(
      Comparison = meta_3B$Comparison, Key = mitra_spec_3B$Key
    ) %>%
      dplyr::left_join(dplyr::select(meta_3B, Comparison, Dataset, Model), by = "Comparison") %>%
      dplyr::left_join(mitra_spec_3B, by = "Key") %>%
      dplyr::left_join(dplyr::select(mitra_fgsea, Comparison, Key, NES, Q),
                       by = c("Comparison", "Key")) %>%
      dplyr::mutate(Available = is.finite(NES) & is.finite(Q),
                    Significant = Available & Q < PATHWAY_FDR)
    write_3B(pathway_coverage_3B, "pathway_coverage_ALL")
    module_coverage <- pathway_coverage_3B %>%
      dplyr::group_by(Biology, Biology_order) %>%
      dplyr::summarise(
        Tested = dplyr::n_distinct(Comparison[Available]),
        Significant = dplyr::n_distinct(Comparison[Significant]),
        Significant_down = dplyr::n_distinct(Comparison[Significant & NES < 0]),
        Significant_up = dplyr::n_distinct(Comparison[Significant & NES > 0]),
        Tested_pathway_contrasts = sum(Available),
        Significant_pathway_contrasts = sum(Significant),
        .groups = "drop"
      )
    write_3B(module_coverage, "module_fgsea_coverage")
    # Match to exact originating GMT pathway, not simply any pathway in its module.
    le3B <- mitra_fgsea %>%
      dplyr::filter(is.finite(Q), Q < PATHWAY_FDR) %>%
      dplyr::select(Comparison, Model, Key, Biology, Biology_order, NES, Q, leadingEdge) %>%
      tidyr::separate_rows(leadingEdge, sep = ";\\s*") %>%
      dplyr::mutate(Gene = toupper(trimws(leadingEdge))) %>%
      dplyr::filter(!is.na(Gene), nzchar(Gene), !Gene %in% c("NA", "NULL")) %>%
      dplyr::semi_join(pathway_membership, by = c("Gene", "Key", "Biology", "Biology_order")) %>%
      dplyr::distinct(Comparison, Key, Gene, .keep_all = TRUE)
    if (!nrow(le3B)) warning("No significant MITRA leading edges; gene-level testing is unaffected.")
    write_3B(le3B, "significant_pathway_leading_edges")
    # Gene recurrence is collapsed over overlapping pathways, not counted repeatedly.
    gene_frequency <- le3B %>%
      dplyr::group_by(Biology, Biology_order, Gene) %>%
      dplyr::summarise(
        Hits = dplyr::n_distinct(Comparison), Models = dplyr::n_distinct(Model),
        Down_hits = dplyr::n_distinct(Comparison[NES < 0]),
        Up_hits = dplyr::n_distinct(Comparison[NES > 0]),
        Down_models = dplyr::n_distinct(Model[NES < 0]),
        Up_models = dplyr::n_distinct(Model[NES > 0]),
        Pathway_hits = dplyr::n_distinct(Key), .groups = "drop"
      )
    write_3B(gene_frequency, "all_leading_edge_gene_frequencies")
    all_gene_annotations <- module_membership %>%
      dplyr::left_join(gene_replicability, by = "Gene") %>%
      dplyr::left_join(gene_frequency, by = c("Gene", "Biology", "Biology_order")) %>%
      dplyr::left_join(module_coverage, by = c("Biology", "Biology_order")) %>%
      dplyr::left_join(module_membership_audit, by = "Gene") %>%
      dplyr::mutate(
        dplyr::across(c(Hits, Models, Down_hits, Up_hits, Down_models, Up_models, Pathway_hits),
                      ~dplyr::coalesce(.x, 0L)),
        Leading_edge_fraction = dplyr::if_else(Significant > 0,
                                              Hits / pmax(Significant, 1), NA_real_),
        Leading_edge_support = Hits > 0,
        Directional_LE_hits = dplyr::case_when(
          Preferred_direction == "Down" ~ Down_hits,
          Preferred_direction == "Up" ~ Up_hits, TRUE ~ 0L),
        Directional_LE_models = dplyr::case_when(
          Preferred_direction == "Down" ~ Down_models,
          Preferred_direction == "Up" ~ Up_models, TRUE ~ 0L),
        Directional_LE_fraction = dplyr::if_else(Hits > 0,
                                               Directional_LE_hits / pmax(Hits, 1), NA_real_),
        Directional_LE_support = Directional_LE_hits > 0
      )
    write_3B(all_gene_annotations, "ALL_gene_statistical_and_LE_annotations")
    # ============================================================
    # 18. STATISTICALLY SELECT MITRA GENES
    # ============================================================
    #
    # IMPORTANT:
    #
    # There is NO top-N gene selection.
    #
    # Every gene satisfying the primary replicability FDR
    # threshold is retained.
    #
    # Genes belonging to multiple modules are displayed
    # once and assigned to the module with strongest
    # directionally concordant leading-edge support.
    #
    # Full multiple-module membership is preserved in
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
        Biology_order
      ) %>%
      # Each selected gene is displayed only once.
      dplyr::distinct(
        Gene,
        .keep_all = TRUE
      ) %>%
      dplyr::arrange(
        Biology_order,
        Preferred_direction,
        Q_replication,
        P_replication,
        Gene
      )
    write_3B(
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
    write_3B(
      selected_LE_genes,
      "replicable_leading_edge_genes"
    )
    # ============================================================
    # 19. SUMMARIZE STATISTICAL SELECTION PER MODULE
    # ============================================================
    #
    # Membership-based counts include a gene in every
    # module to which it belongs.
    #
    # Displayed_Genes counts unique heatmap assignments.
    # ============================================================
    module_selection_summary <- all_gene_annotations %>%
      dplyr::group_by(
        Biology,
        Biology_order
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
            Biology,
            Biology_order,
            name = "Displayed_Genes"
          ),
        by = c(
          "Biology",
          "Biology_order"
        )
      ) %>%
      dplyr::mutate(
        Displayed_Genes = dplyr::coalesce(
          Displayed_Genes,
          0L
        )
      ) %>%
      dplyr::arrange(
        Biology_order
      )
    print(
      module_selection_summary,
      n = Inf,
      width = Inf
    )
    write_3B(
      module_selection_summary,
      "module_selection_summary"
    )
    # ============================================================
    # 20. OVERALL STATISTICAL SELECTION SUMMARY
    # ============================================================
    selection_summary_3B <- tibble::tibble(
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
      N_Contrasts = nrow(meta_3B),
      Required_Replicating_Models = MIN_REPLICATING_MODELS,
      Gene_FDR = GENE_FDR,
      FDR_Method = FDR_METHOD
    )
    print(
      selection_summary_3B,
      width = Inf
    )
    write_3B(
      selection_summary_3B,
      "overall_statistical_summary"
    )
    # ============================================================
    # 21. FIGURE 3B: GENE-LEVEL HEATMAP
    # ============================================================
    #
    # Generate the heatmap only if at least one gene meets
    # the predefined statistical criteria.
    #
    # Do not automatically relax the FDR or replication
    # threshold to force a populated heatmap.
    # ============================================================
    p3B <- NULL
    z3B <- NULL
    row_meta_3B <- NULL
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
      # C. COLUMN ORDERING AND POSITIONS
      # ==========================================================
      column_meta_3B <- meta_3B %>%
        dplyr::mutate(
          Short_label = paste0(
            compact_gene_group(Numerator),
            " / ",
            compact_gene_group(Denominator),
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
      row_meta_3B <- selected_genes %>%
        dplyr::mutate(
          Gap = dplyr::if_else(
            Biology != dplyr::lag(
              Biology,
              default = dplyr::first(Biology)
            ),
            BIOLOGY_GAP,
            0
          ),
          Y0 = dplyr::row_number() +
            cumsum(Gap),
          Y = max(Y0) + 1 - Y0
        )
      stopifnot(
        !anyDuplicated(row_meta_3B$Gene),
        !anyDuplicated(column_meta_3B$Comparison)
      )
      # ==========================================================
      # E. COMPLETE GENE-BY-COMPARISON MATRIX
      # ==========================================================
      #
      # Reuse the rank files already loaded in Section 7.
      # Avoid reading every rank file a second time.
      # ==========================================================
      rank_data_3B <- all_mitra_ranks %>%
        dplyr::filter(
          Gene %in% selected_genes$Gene
        )
      z3B <- tidyr::expand_grid(
        Comparison = column_meta_3B$Comparison,
        Gene = row_meta_3B$Gene
      ) %>%
        dplyr::left_join(
          rank_data_3B,
          by = c(
            "Comparison",
            "Gene"
          )
        ) %>%
        dplyr::left_join(
          column_meta_3B,
          by = "Comparison"
        ) %>%
        dplyr::left_join(
          row_meta_3B,
          by = "Gene"
        )
      if (!any(is.finite(z3B$Wald))) {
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
      wald_values <- z3B$Wald[is.finite(z3B$Wald)]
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
        column_meta_3B$X
      ) - 0.5
      xright <- max(
        column_meta_3B$X
      ) + 0.5
      ytop <- max(
        row_meta_3B$Y
      ) + 0.5
      ybottom <- min(
        row_meta_3B$Y
      ) - 0.5
      module_x <- xleft -
        MODULE_WIDTH -
        GENE_WIDTH -
        LABEL_GAP
      gene_x <- module_x +
        MODULE_WIDTH +
        LABEL_GAP
      # ==========================================================
      # H. MITRA MODULE ANNOTATION BLOCKS
      # ==========================================================
      # module_headers <- row_meta_3B %>%
      #   dplyr::group_by(
      #     Biology,
      #     Biology_order
      #   ) %>%
      #   dplyr::summarise(
      #     Ymin = min(Y) - 0.48,
      #     Ymax = max(Y) + 0.48,
      #     Ymid = mean(
      #       c(Ymin, Ymax)
      #     ),
      #     N_genes = dplyr::n(),
      #     .groups = "drop"
      #   )
      module_headers <- row_meta_3B %>%
        dplyr::group_by(
          Biology,
          Biology_order
        ) %>%
        dplyr::summarise(
          Ymin = min(Y) - 0.48,
          Ymax = max(Y) + 0.48,
          Ymid = mean(c(Ymin, Ymax)),
          N_genes = dplyr::n(),
          .groups = "drop"
        ) %>%
        dplyr::mutate(
          Biology_display = dplyr::case_when(
            Biology == "Mitochondrial translation" ~
              "Mitochondrial\ntranslation",
            Biology == "Cytosolic translation" ~
              "Cytosolic\ntranslation",
            Biology == "Mitochondrial protein import" ~
              "Mitochondrial\nprotein import",
            TRUE ~ as.character(Biology)
          )
        )
      # ==========================================================
      # I. EXPERIMENTAL MODEL HEADINGS
      # ==========================================================
      model_headers_3B <- column_meta_3B %>%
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
      figure_caption_3B <- stringr::str_wrap(
        paste0(
          "MITRA genes selected by directional partial conjunction ",
          "testing across at least ",
          MIN_REPLICATING_MODELS,
          " of ",
          N_MODELS,
          " experimental models (at least one contrast per model); ",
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
      p3B <- ggplot() +
        # --------------------------------------------------------
      # Gene-level Wald statistic tiles
      # --------------------------------------------------------
      geom_tile(
        data = z3B,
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
      # MITRA module annotation blocks
      # --------------------------------------------------------
      geom_rect(
        data = module_headers,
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
      # MITRA module labels
      # --------------------------------------------------------
      # geom_text(
      #   data = module_headers,
      #   aes(
      #     x = module_x + 0.15,
      #     y = Ymid,
      #     label = Biology
      #   ),
      #   hjust = 0,
      #   size = BIOLOGY_FONT,
      #   fontface = "bold",
      #   colour = "#303B45"
      # ) +

      geom_text(
        data = module_headers,
        aes(
          x = module_x + 0.15,
          y = Ymid,
          label = Biology_display
        ),
        hjust = 0,
        vjust = 0.5,
        size = BIOLOGY_FONT,
        fontface = "bold",
        lineheight = 0.9,
        colour = "#303B45"
      ) +
        # --------------------------------------------------------
      # Human gene symbols
      # --------------------------------------------------------
      geom_text(
        data = row_meta_3B,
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
        data = model_headers_3B,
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
        data = model_headers_3B,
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
        breaks = column_meta_3B$X,
        labels = column_meta_3B$Short_label,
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
          caption = figure_caption_3B
        )
      # ==========================================================
      # L. SAVE COMPLETE GENE-LEVEL HEATMAP
      # ==========================================================
      save_panel(
        p3B,
        "Fig3B_MITRA_replicable_genes",
        z3B,
        w = W,
        h = H
      )
      write_3B(
        column_meta_3B,
        "comparison_labels"
      )
      write_3B(
        row_meta_3B,
        "gene_labels"
      )
      write_3B(
        tibble::tibble(
          Wald_observed_min = min(
            z3B$Wald,
            na.rm = TRUE
          ),
          Wald_observed_max = max(
            z3B$Wald,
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
      preview_plot(p3B)
    } else {
      skip(
        "Fig3B_MITRA_replicable_genes",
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
        "The full statistical results have been exported. Any existing heatmap from an earlier run is not current. ",
        "Do not automatically relax the threshold."
      )
    }
    # ============================================================
    # 22. ADDITIONAL PANEL:
    # FRACTION OF STATISTICALLY SELECTED GENES PER MODULE
    # ============================================================
    #
    # Quantifies the extent of statistically supported
    # remodeling across MITRA modules.
    #
    # Denominator = all genes in the original module GMT.
    #
    # This is a descriptive comparison, not a statistical
    # test of differences between MITRA modules.
    # ============================================================
    plot_summary_3B <- module_selection_summary %>%
      dplyr::mutate(
        Biology = factor(
          Biology,
          levels = rev(module_inventory_3B$Biology)
        ),
        Count_label = paste0(
          Selected_Genes,
          "/",
          Total_Genes
        )
      )
    # Ensure sensible scaling even if no genes are selected.
    fraction_max <- max(
      plot_summary_3B$Selected_Fraction,
      na.rm = TRUE
    )
    fraction_axis_max <- if (
      fraction_max > 0
    ) {
      min(
        1,
        max(
          0.10,
          fraction_max * 1.15
        )
      )
    } else {
      1
    }
    # ------------------------------------------------------------
    # Generate publication-ready summary bar plot
    # ------------------------------------------------------------
    p3B_summary <- ggplot(
      plot_summary_3B,
      aes(
        x = Biology,
        y = Selected_Fraction
      )
    ) +
      geom_col(
        fill = teal,
        width = 0.7,
        colour = NA
      ) +
      geom_text(
        aes(
          label = Count_label
        ),
        hjust = -0.15,
        size = 3.3,
        colour = "#20252A"
      ) +
      coord_flip(
        clip = "off"
      ) +
      scale_y_continuous(
        labels = scales::label_percent(
          accuracy = 1
        ),
        limits = c(
          0,
          fraction_axis_max
        ),
        expand = expansion(
          mult = c(0, 0.15)
        )
      ) +
      theme_classic() +
      theme(
        plot.title = element_blank(),
        plot.subtitle = element_blank(),
        panel.border = element_blank(),
        panel.grid = element_blank(),
        axis.line.x = element_line(
          colour = "#8B949E",
          linewidth = 0.4
        ),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(
          size = 10,
          colour = "#20252A"
        ),
        axis.text.y = element_text(
          size = 11,
          colour = "#20252A"
        ),
        axis.title.x = element_text(
          size = 11,
          face = "plain",
          margin = margin(t = 7)
        ),
        legend.position = "none",
        plot.caption = element_text(
          size = 8,
          hjust = 0,
          lineheight = 1.1,
          margin = margin(t = 6)
        ),
        plot.caption.position = "plot",
        plot.margin = margin(
          8, 30, 8, 8
        )
      ) +
      labs(
        title = NULL,
        x = NULL,
        y = "Fraction of MITRA module genes selected",
        caption = stringr::str_wrap(
          paste0(
            FDR_METHOD,
            "-adjusted replicability q < ",
            GENE_FDR,
            "; at least ",
            MIN_REPLICATING_MODELS,
            " of ",
            N_MODELS,
            " experimental models. ",
            "Denominator: unique GMT genes per module."
          ),
          width = 85
        )
      )
    save_panel(
      p3B_summary,
      "Fig3B_module_gene_selection_fraction",
      module_selection_summary,
      w = 4.5,
      h = 3.2
    )
    preview_plot(p3B_summary)
    # ============================================================
    # 23. REPLICATION REQUIREMENT SENSITIVITY ANALYSIS
    # ============================================================
    #
    # Evaluate alternative replication requirements without
    # changing the primary gene-selection threshold.
    #
    # Results are exported only.
    # ============================================================
    replication_sensitivity_3B <- purrr::map_dfr(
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
    write_3B(
      replication_sensitivity_3B,
      "replication_sensitivity_ALL"
    )
    # ------------------------------------------------------------
    # Summarize sensitivity analyses
    # ------------------------------------------------------------
    sensitivity_summary_3B <- replication_sensitivity_3B %>%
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
    write_3B(
      sensitivity_summary_3B,
      "replication_sensitivity_summary"
    )
    print(
      sensitivity_summary_3B,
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
      "FIGURE 3B ANALYSIS COMPLETE"
    )
    message(
      "=================================================="
    )
    message(
      "Candidate MITRA genes: ",
      length(candidate_universe)
    )
    message(
      "Experimental models: ",
      N_MODELS
    )
    message(
      "Treatment comparisons: ",
      nrow(meta_3B)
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
    # END OF FIGURE 3B
    # ============================================================

    # Return results without modifying Figure 2D objects in the global environment.
    invisible(list(
      heatmap = p3B,
      heatmap_data = z3B,
      gene_replicability = gene_replicability,
      selected_genes = selected_genes,
      selected_LE_genes = selected_LE_genes,
      module_selection_summary = module_selection_summary,
      selection_summary = selection_summary_3B,
      sensitivity_summary = sensitivity_summary_3B,
      module_summary_plot = p3B_summary
    ))
  }

  # Execute the primary analysis. Outputs are written to this panel’s plots and results directories.
  fig3B <- run_fig3B()

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
