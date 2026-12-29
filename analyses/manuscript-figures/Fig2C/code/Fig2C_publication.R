# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig2C"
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
  # FIGURE 2C
  # Sample-level OXPHOS and fatty acid oxidation remodeling
  # ============================================================
  #
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Analysis:
  #   1. Load original DESeq2 objects
  #   2. Calculate variance-stabilized expression
  #   3. Resolve duplicated gene symbols
  #   4. Match OXPHOS and FAO pathway genes
  #   5. Audit pathway coverage
  #   6. Remove overlapping pathway genes
  #   7. Calculate sample-level expression scores
  #   8. Center scores relative to available controls
  #   9. Calculate model-specific descriptive correlations
  #  10. Generate publication-ready scatter plots
  #
  # No DESeq2 differential expression or fgsea recalculation.
  # 1. ANALYSIS PARAMETERS
  # ============================================================

  OXPHOS_PATH <- "OXPHOS"
  FAO_PATH <- "Metabolism: Fatty Acid Oxidation"

  # Minimum number of genes required to calculate a score
  MIN_SCORE_GENES <- 3L

  # Preferred minimum number of genes
  # A warning is generated below this threshold
  PREFERRED_SCORE_GENES <- 10L

  # ------------------------------------------------------------
  # Shared gene handling
  # ------------------------------------------------------------
  #
  # "OXPHOS_only":
  #   Remove shared genes from OXPHOS.
  #   Preserve the complete FAO gene set.
  #
  # "both":
  #   Remove shared genes from both pathways.
  #
  # "none":
  #   Retain shared genes in both pathways.
  #   Useful for sensitivity analysis.
  #
  # ------------------------------------------------------------

  OVERLAP_MODE <- "OXPHOS_only"

  stopifnot(
    OVERLAP_MODE %in% c(
      "OXPHOS_only",
      "both",
      "none"
    )
  )

  # Continue processing other models if one model fails.
  # Failed models are reported and exported.

  ALLOW_PARTIAL_MODELS <- TRUE

  # ============================================================
  # 2. PUBLICATION-READY FORMATTING
  # ============================================================

  W <- 11
  H <- 3.2

  POINT_SIZE <- 3.2
  POINT_ALPHA <- 0.90

  AXIS_FONT <- 10
  AXIS_TITLE_FONT <- 12
  MODEL_FONT <- 11
  LEGEND_FONT <- 10
  CORRELATION_FONT <- 3.2
  CAPTION_FONT <- 8

  # Match treatment colors from Figure 2A

  drug_colors_2C <- c(
    "Control" = "#9CA3AF",
    "BI inhibitor" = "#315A94",
    "Poziotinib" = "#CB9867"
  )

  # Match experimental model ordering from Figure 2A

  model_order_2C <- c(
    "NCI-H2170-YVMA",
    "NCI-H1781",
    "AU565",
    "OE19",
    "CTG-2534"
  )

  # ============================================================
  # 3. IDENTIFY ELIGIBLE HUMAN EXPERIMENTAL MODELS
  # ============================================================

  design_2C <- meta %>%
    dplyr::filter(
      Species == "Human",
      grepl(
        "^Treatment_vs_control",
        Contrast_type
      )
    ) %>%
    dplyr::distinct(
      Dataset,
      Model,
      Species
    )

  if (!nrow(design_2C)) {
    stop("No eligible human experimental models.")
  }

  print(design_2C, n = Inf)

  # ============================================================
  # 4. SAMPLE-LEVEL PATHWAY SCORING FUNCTION
  # ============================================================

  score_oxphos_fao <- function(
      accession,
      model,
      sp
  ) {

    message(
      "\n",
      "==================================================",
      "\nScoring: ", accession, " | ", model,
      "\n=================================================="
    )

    # ----------------------------------------------------------
    # A. Construct input filenames
    # ----------------------------------------------------------

    stem <- gsub(
      "[^A-Za-z0-9_.-]+",
      "_",
      paste(
        accession,
        model,
        sep = "_"
      )
    )

    rds_file <- file.path(
      de_dir,
      paste0(stem, "_DESeq2.rds")
    )

    mapping_file <- file.path(
      de_dir,
      paste0(accession, "_gene_mapping.csv")
    )

    # Validate required files

    if (!file.exists(rds_file)) {
      stop("Missing DESeq2 object: ", rds_file)
    }

    if (!file.exists(mapping_file)) {
      stop("Missing gene mapping: ", mapping_file)
    }

    # ----------------------------------------------------------
    # B. Load original DESeq2 object
    # ----------------------------------------------------------

    obj <- readRDS(rds_file)

    mp <- readr::read_csv(
      mapping_file,
      show_col_types = FALSE
    )

    if (!all(c("GeneID", "Gene") %in% names(mp))) {
      stop("Gene mapping must contain GeneID and Gene columns.")
    }

    # Clean mapping table

    mp <- mp %>%
      dplyr::transmute(
        GeneID = as.character(GeneID),
        Gene = trimws(as.character(Gene))
      ) %>%
      dplyr::filter(
        !is.na(GeneID),
        nzchar(GeneID),
        !is.na(Gene),
        nzchar(Gene)
      ) %>%
      dplyr::distinct()

    # Exclude ambiguous gene IDs mapping to multiple symbols

    ambiguous_ids <- mp %>%
      dplyr::count(GeneID) %>%
      dplyr::filter(n > 1) %>%
      dplyr::pull(GeneID)

    if (length(ambiguous_ids)) {

      warning(
        model,
        ": excluding ",
        length(ambiguous_ids),
        " ambiguous gene mappings."
      )

      mp <- mp %>%
        dplyr::filter(!GeneID %in% ambiguous_ids)
    }

    # ----------------------------------------------------------
    # C. Variance-stabilizing transformation
    # ----------------------------------------------------------

    V <- SummarizedExperiment::assay(
      DESeq2::varianceStabilizingTransformation(
        obj,
        blind = FALSE
      )
    )

    message(
      "Original expression matrix: ",
      nrow(V),
      " genes x ",
      ncol(V),
      " samples"
    )

    # ----------------------------------------------------------
    # D. Resolve duplicated gene symbols
    # ----------------------------------------------------------
    # Retain the gene identifier with the highest mean
    # VST expression for each gene symbol.
    # ----------------------------------------------------------

    ids <- tibble::tibble(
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
        Gene_key = toupper(trimws(Gene))
      ) %>%
      dplyr::arrange(
        dplyr::desc(Mean),
        GeneID
      ) %>%
      dplyr::distinct(
        Gene_key,
        .keep_all = TRUE
      )

    if (!nrow(ids)) {
      stop("No gene identifiers successfully mapped: ", model)
    }

    V <- V[
      ids$GeneID,
      ,
      drop = FALSE
    ]

    rownames(V) <- ids$Gene_key

    stopifnot(
      !anyDuplicated(rownames(V))
    )

    message(
      "Mapped unique gene symbols: ",
      nrow(V)
    )

    # ----------------------------------------------------------
    # E. Identify treatment and control groups
    # ----------------------------------------------------------

    model_meta <- meta %>%
      dplyr::filter(
        Dataset == accession,
        Model == model,
        Species == sp,
        grepl(
          "^Treatment_vs_control",
          Contrast_type
        )
      )

    control_groups <- unique(
      model_meta$Denominator
    )

    treatment_groups <- model_meta %>%
      dplyr::distinct(
        Numerator,
        Drug
      )

    if (anyDuplicated(treatment_groups$Numerator)) {
      stop("Conflicting drug assignments: ", model)
    }

    message(
      "Control groups: ",
      paste(control_groups, collapse = ", ")
    )

    # ----------------------------------------------------------
    # F. Construct sample metadata
    # ----------------------------------------------------------

    cd <- as.data.frame(
      SummarizedExperiment::colData(obj)
    )

    if (!"Group" %in% names(cd)) {
      stop("DESeq2 colData does not contain Group: ", model)
    }

    if (!all(colnames(V) %in% rownames(cd))) {
      stop("Expression columns and sample metadata do not match.")
    }

    sample_meta <- tibble::tibble(
      Sample_id = colnames(V),
      Group = as.character(
        cd[colnames(V), "Group"]
      )
    ) %>%
      dplyr::left_join(
        treatment_groups,
        by = c("Group" = "Numerator")
      ) %>%
      dplyr::mutate(
        Treatment = dplyr::case_when(
          Group %in% control_groups ~
            "Control",
          Drug %in% c("BI-1622", "BI-4142") ~
            "BI inhibitor",
          Drug == "Poziotinib" ~
            "Poziotinib",
          TRUE ~ NA_character_
        )
      )

    # Report excluded samples

    excluded_samples <- sample_meta %>%
      dplyr::filter(is.na(Treatment))

    if (nrow(excluded_samples)) {

      warning(
        model,
        ": excluding ",
        nrow(excluded_samples),
        " samples without recognized treatment assignment."
      )
    }

    sample_meta <- sample_meta %>%
      dplyr::filter(!is.na(Treatment))

    if (nrow(sample_meta) < 3) {
      stop("Fewer than three eligible samples: ", model)
    }

    V <- V[
      ,
      sample_meta$Sample_id,
      drop = FALSE
    ]

    # Display sample counts

    sample_counts <- sample_meta %>%
      dplyr::count(
        Group,
        Treatment,
        name = "N"
      )

    print(
      sample_counts,
      n = Inf
    )

    # ----------------------------------------------------------
    # G. Remove zero-variance and nonfinite genes
    # ----------------------------------------------------------

    gene_sd <- apply(
      V,
      1,
      stats::sd
    )

    keep_genes <- is.finite(gene_sd) &
      gene_sd > 0

    V <- V[
      keep_genes,
      ,
      drop = FALSE
    ]

    if (!nrow(V)) {
      stop("No variable genes remaining: ", model)
    }

    # Gene-wise standardized VST expression

    Vz <- t(
      scale(t(V))
    )

    # Remove any remaining nonfinite rows

    Vz <- Vz[

      apply(
        Vz,
        1,
        function(x) all(is.finite(x))
      ),
      ,
      drop = FALSE
    ]

    message(
      "Variable genes available for scoring: ",
      nrow(Vz)
    )

    # ==========================================================
    # H. LOAD PATHWAY DEFINITIONS
    # ==========================================================

    gs <- get_gmt(sp)

    ox_key <- canon(OXPHOS_PATH)
    fao_key <- canon(FAO_PATH)

    if (!ox_key %in% names(gs)) {
      stop("OXPHOS pathway missing from GMT: ", model)
    }

    if (!fao_key %in% names(gs)) {
      stop("FAO pathway missing from GMT: ", model)
    }

    # Original GMT gene membership

    ox_gmt <- unique(
      toupper(trimws(gs[[ox_key]]))
    )

    fao_gmt <- unique(
      toupper(trimws(gs[[fao_key]]))
    )

    ox_gmt <- ox_gmt[
      !is.na(ox_gmt) & nzchar(ox_gmt)
    ]

    fao_gmt <- fao_gmt[
      !is.na(fao_gmt) & nzchar(fao_gmt)
    ]

    if (!length(ox_gmt) || !length(fao_gmt)) {
      stop("Empty OXPHOS or FAO GMT pathway: ", model)
    }

    # ----------------------------------------------------------
    # I. Match pathway genes before variance filtering
    # ----------------------------------------------------------

    ox_mapped <- intersect(
      ox_gmt,
      ids$Gene_key
    )

    fao_mapped <- intersect(
      fao_gmt,
      ids$Gene_key
    )

    # ----------------------------------------------------------
    # J. Match pathway genes after variance filtering
    # ----------------------------------------------------------

    ox_matched <- intersect(
      ox_gmt,
      rownames(Vz)
    )

    fao_matched <- intersect(
      fao_gmt,
      rownames(Vz)
    )

    # ----------------------------------------------------------
    # K. Identify overlapping pathway genes
    # ----------------------------------------------------------

    shared_genes <- intersect(
      ox_matched,
      fao_matched
    )

    # Initialize final pathway memberships

    ox_genes <- ox_matched

    fao_genes <- fao_matched

    # ----------------------------------------------------------
    # L. Remove overlapping genes
    # ----------------------------------------------------------

    if (OVERLAP_MODE == "OXPHOS_only") {

      # Preserve the complete FAO signature.
      # Remove overlapping genes from OXPHOS.

      ox_genes <- setdiff(
        ox_matched,
        shared_genes
      )

      fao_genes <- fao_matched
    } else if (OVERLAP_MODE == "both") {

      # Remove overlapping genes from both pathways

      ox_genes <- setdiff(
        ox_matched,
        shared_genes
      )

      fao_genes <- setdiff(
        fao_matched,
        shared_genes
      )
    } else if (OVERLAP_MODE == "none") {

      # Retain shared genes in both pathways

      ox_genes <- ox_matched

      fao_genes <- fao_matched
    }

    # Confirm scoring signatures do not overlap
    # when overlap removal has been requested

    if (OVERLAP_MODE != "none") {

      stopifnot(
        length(
          intersect(ox_genes, fao_genes)
        ) == 0
      )
    }

    # ==========================================================
    # M. PATHWAY COVERAGE DIAGNOSTICS
    # ==========================================================

    coverage <- tibble::tibble(
      Dataset = accession,
      Model = model,
      Species = sp,
      Pathway = c(
        "OXPHOS",
        "Fatty acid oxidation"
      ),
      GMT_genes = c(
        length(ox_gmt),
        length(fao_gmt)
      ),
      Mapped_genes = c(
        length(ox_mapped),
        length(fao_mapped)
      ),
      Variable_genes = c(
        length(ox_matched),
        length(fao_matched)
      ),
      Shared_genes = length(shared_genes),
      Final_genes = c(
        length(ox_genes),
        length(fao_genes)
      ),
      Overlap_mode = OVERLAP_MODE
    ) %>%
      dplyr::mutate(
        Mapping_coverage =
          Mapped_genes / GMT_genes,
        Final_coverage =
          Final_genes / GMT_genes,
        Genes_lost_mapping =
          GMT_genes - Mapped_genes,
        Genes_lost_variance_filter =
          Mapped_genes - Variable_genes,
        Genes_lost_overlap_filter =
          Variable_genes - Final_genes,
        Coverage_status = dplyr::case_when(
          Final_genes < MIN_SCORE_GENES ~
            "Insufficient",
          Final_genes < PREFERRED_SCORE_GENES ~
            "Low coverage",
          TRUE ~ "Adequate gene count"
        )
      )

    # ----------------------------------------------------------
    # Print pathway coverage
    # ----------------------------------------------------------

    message(
      "\nPathway coverage: ",
      model
    )

    print(
      coverage,
      n = Inf,
      width = Inf
    )

    message(
      "OXPHOS final genes: ",
      length(ox_genes)
    )

    message(
      "FAO final genes: ",
      length(fao_genes)
    )

    message(
      "Overlapping genes: ",
      length(shared_genes)
    )

    message(
      "Overlap removal strategy: ",
      OVERLAP_MODE
    )

    # ----------------------------------------------------------
    # Save model-specific coverage diagnostics
    # ----------------------------------------------------------

    readr::write_csv(
      coverage,
      file.path(
        out,
        paste0(
          "Fig2C_",
          stem,
          "_pathway_coverage.csv"
        )
      )
    )

    # ==========================================================
    # N. EXACT GENE MEMBERSHIP AUDIT
    # ==========================================================

    gene_audit <- dplyr::bind_rows(

      # OXPHOS membership

      tibble::tibble(
        Pathway = "OXPHOS",
        Gene = ox_gmt,
        Mapped = ox_gmt %in% ox_mapped,
        Variable = ox_gmt %in% ox_matched,
        Shared = ox_gmt %in% shared_genes,
        Included = ox_gmt %in% ox_genes
      ),

      # Fatty acid oxidation membership

      tibble::tibble(
        Pathway = "Fatty acid oxidation",
        Gene = fao_gmt,
        Mapped = fao_gmt %in% fao_mapped,
        Variable = fao_gmt %in% fao_matched,
        Shared = fao_gmt %in% shared_genes,
        Included = fao_gmt %in% fao_genes
      )
    ) %>%
      dplyr::mutate(
        Dataset = accession,
        Model = model,
        Species = sp,
        Overlap_mode = OVERLAP_MODE
      )

    readr::write_csv(
      gene_audit,
      file.path(
        out,
        paste0(
          "Fig2C_",
          stem,
          "_gene_audit.csv"
        )
      )
    )

    # ==========================================================
    # O. VALIDATE PATHWAY GENE COUNTS
    # ==========================================================

    if (
      length(ox_genes) < MIN_SCORE_GENES ||
      length(fao_genes) < MIN_SCORE_GENES
    ) {

      failure_reason <- paste0(
        "Insufficient matched pathway genes: ",
        model,
        "; OXPHOS = ", length(ox_genes),
        "; FAO = ", length(fao_genes),
        "; minimum required = ", MIN_SCORE_GENES
      )

      warning(failure_reason)

      # Return diagnostic information rather than terminate
      # analysis of all remaining models.

      return(
        list(
          status = "Skipped",
          reason = failure_reason,
          Dataset = accession,
          Model = model,
          scores = NULL,
          membership = NULL,
          coverage = coverage,
          gene_audit = gene_audit
        )
      )
    }

    # ----------------------------------------------------------
    # Warn about small pathway signatures
    # ----------------------------------------------------------

    if (
      length(ox_genes) < PREFERRED_SCORE_GENES ||
      length(fao_genes) < PREFERRED_SCORE_GENES
    ) {

      warning(
        model,
        ": small pathway signature. ",
        "OXPHOS = ", length(ox_genes),
        "; FAO = ", length(fao_genes),
        ". Interpret pathway scores cautiously."
      )
    }

    # ==========================================================
    # P. CALCULATE SAMPLE-LEVEL PATHWAY SCORES
    # ==========================================================

    scores <- sample_meta %>%
      dplyr::mutate(
        Dataset = accession,
        Model = model,
        Species = sp,
        OXPHOS_score = colMeans(
          Vz[
            ox_genes,
            Sample_id,
            drop = FALSE
          ]
        ),
        FAO_score = colMeans(
          Vz[
            fao_genes,
            Sample_id,
            drop = FALSE
          ]
        ),
        Time = as.numeric(
          stringr::str_match(
            Group,
            "_([0-9.]+)h$"
          )[, 2]
        ),
        N_OXPHOS = length(ox_genes),
        N_FAO = length(fao_genes),
        N_shared = length(shared_genes),
        Overlap_mode = OVERLAP_MODE
      )

    # ----------------------------------------------------------
    # Q. Center pathway scores relative to controls
    # ----------------------------------------------------------

    ctrl <- scores %>%
      dplyr::filter(
        Treatment == "Control"
      )

    if (!nrow(ctrl)) {
      stop("No available control samples: ", model)
    }

    control_oxphos_mean <- mean(
      ctrl$OXPHOS_score
    )

    control_fao_mean <- mean(
      ctrl$FAO_score
    )

    scores <- scores %>%
      dplyr::mutate(
        OXPHOS_centered =
          OXPHOS_score - control_oxphos_mean,
        FAO_centered =
          FAO_score - control_fao_mean,
        N_control = nrow(ctrl)
      )

    stopifnot(
      all(is.finite(scores$OXPHOS_centered)),
      all(is.finite(scores$FAO_centered))
    )

    # ----------------------------------------------------------
    # R. Save exact final scoring membership
    # ----------------------------------------------------------

    membership <- dplyr::bind_rows(
      tibble::tibble(
        Pathway = "OXPHOS",
        Gene = ox_genes
      ),
      tibble::tibble(
        Pathway = "Fatty acid oxidation",
        Gene = fao_genes
      )
    ) %>%
      dplyr::mutate(
        Dataset = accession,
        Model = model,
        Species = sp,
        Overlap_mode = OVERLAP_MODE
      )

    message(
      "Successfully scored ",
      nrow(scores),
      " samples in ",
      model
    )

    # ----------------------------------------------------------
    # Return all model-specific results
    # ----------------------------------------------------------

    list(
      status = "Success",
      reason = NA_character_,
      Dataset = accession,
      Model = model,
      scores = scores,
      membership = membership,
      coverage = coverage,
      gene_audit = gene_audit
    )
  }

  # ============================================================
  # 5. SAFE MODEL SCORING WRAPPER
  # ============================================================
  # Prevent one failed experimental model from terminating
  # the complete analysis.
  # ============================================================

  score_oxphos_fao_safe <- function(
      accession,
      model,
      sp
  ) {

    tryCatch(
      score_oxphos_fao(
        accession = accession,
        model = model,
        sp = sp
      ),
      error = function(e) {

        reason <- conditionMessage(e)

        warning(
          "Figure 2C model failed: ",
          accession,
          " | ",
          model,
          " | ",
          reason
        )

        list(
          status = "Failed",
          reason = reason,
          Dataset = accession,
          Model = model,
          scores = NULL,
          membership = NULL,
          coverage = NULL,
          gene_audit = NULL
        )
      }
    )
  }

  # ============================================================
  # 6. RUN SAMPLE-LEVEL SCORING ACROSS HUMAN MODELS
  # ============================================================

  score_results_2C <- purrr::pmap(
    list(
      design_2C$Dataset,
      design_2C$Model,
      design_2C$Species
    ),
    score_oxphos_fao_safe
  )

  # ============================================================
  # 7. EXPORT MODEL PROCESSING STATUS
  # ============================================================

  status_2C <- purrr::map_dfr(
    score_results_2C,
    function(x) {

      tibble::tibble(
        Dataset = x$Dataset,
        Model = x$Model,
        Status = x$status,
        Reason = x$reason
      )
    }
  )

  print(
    status_2C,
    n = Inf,
    width = Inf
  )

  readr::write_csv(
    status_2C,
    file.path(
      out,
      "Fig2C_model_processing_status.csv"
    )
  )

  failed_models_2C <- status_2C %>%
    dplyr::filter(
      Status != "Success"
    )

  readr::write_csv(
    failed_models_2C,
    file.path(
      out,
      "Fig2C_failed_models.csv"
    )
  )

  # ============================================================
  # 8. COMBINE PATHWAY COVERAGE AUDITS
  # ============================================================
  # Combine results from the current analysis only.
  # Avoid accidentally importing stale files from prior runs.
  # ============================================================

  coverage_all_2C <- purrr::map_dfr(
    score_results_2C,
    "coverage"
  )

  if (nrow(coverage_all_2C)) {

    readr::write_csv(
      coverage_all_2C,
      file.path(
        out,
        "Fig2C_ALL_pathway_coverage.csv"
      )
    )

    print(
      coverage_all_2C %>%
        dplyr::select(
          Dataset,
          Model,
          Pathway,
          GMT_genes,
          Mapped_genes,
          Variable_genes,
          Shared_genes,
          Final_genes,
          Coverage_status
        ),
      n = Inf,
      width = Inf
    )
  }

  # ------------------------------------------------------------
  # Combine exact gene audit information
  # ------------------------------------------------------------

  gene_audit_all_2C <- purrr::map_dfr(
    score_results_2C,
    "gene_audit"
  )

  if (nrow(gene_audit_all_2C)) {

    readr::write_csv(
      gene_audit_all_2C,
      file.path(
        out,
        "Fig2C_ALL_gene_audit.csv"
      )
    )
  }

  # ============================================================
  # 9. COMBINE SUCCESSFULLY SCORED SAMPLES
  # ============================================================

  successful_results_2C <- purrr::keep(
    score_results_2C,
    function(x) {

      identical(
        x$status,
        "Success"
      )
    }
  )

  if (!length(successful_results_2C)) {

    stop(
      "No experimental models could be scored. ",
      "Inspect Fig2C_ALL_pathway_coverage.csv and ",
      "Fig2C_model_processing_status.csv."
    )
  }

  if (nrow(failed_models_2C)) {

    warning(
      "Figure 2C excludes the following models: ",
      paste(
        failed_models_2C$Model,
        collapse = ", "
      )
    )

    if (!ALLOW_PARTIAL_MODELS) {

      stop(
        "One or more models failed. ",
        "Inspect the coverage and processing status files."
      )
    }
  }

  # Combine sample scores

  z2C <- purrr::map_dfr(
    successful_results_2C,
    "scores"
  )

  # Combine gene memberships

  gene_membership_2C <- purrr::map_dfr(
    successful_results_2C,
    "membership"
  )

  # ============================================================
  # 10. STANDARDIZE MODEL AND TREATMENT ORDER
  # ============================================================

  z2C <- z2C %>%
    dplyr::mutate(
      Model = stringr::str_replace_all(
        Model,
        "[\u2013\u2212]",
        "-"
      ),
      Model = factor(
        Model,
        levels = model_order_2C
      ),
      Treatment = factor(
        Treatment,
        levels = c(
          "Control",
          "BI inhibitor",
          "Poziotinib"
        )
      )
    )

  if (anyNA(z2C$Model)) {

    stop(
      "Unexpected model name in Figure 2C. ",
      "Update model_order_2C."
    )
  }

  stopifnot(
    !anyDuplicated(
      z2C[
        c("Dataset", "Model", "Sample_id")
      ]
    )
  )

  # Do not silently pool independent datasets
  # under the same experimental model name.

  if (
    nrow(
      dplyr::distinct(
        z2C,
        Dataset,
        Model
      )
    ) != dplyr::n_distinct(z2C$Model)
  ) {

    stop(
      "Multiple datasets found for one model. ",
      "Facet by Dataset and Model instead."
    )
  }

  # ============================================================
  # 11. EXPORT FINAL SCORING GENE MEMBERSHIP
  # ============================================================

  readr::write_csv(
    gene_membership_2C,
    file.path(
      out,
      "Fig2C_pathway_gene_membership.csv"
    )
  )

  # Save individual sample scores

  readr::write_csv(
    z2C,
    file.path(
      out,
      "Fig2C_ALL_sample_scores.csv"
    )
  )

  # ============================================================
  # 12. AUDIT GENE MEMBERSHIP CONSISTENCY ACROSS MODELS
  # ============================================================
  # Scores may use different eligible genes across models.
  # This report identifies genes shared across all
  # successfully scored experimental models.
  # ============================================================

  N_successful_models <- nrow(
    dplyr::distinct(
      gene_membership_2C,
      Dataset,
      Model
    )
  )

  membership_consistency_2C <- gene_membership_2C %>%
    dplyr::distinct(
      Dataset,
      Model,
      Pathway,
      Gene
    ) %>%
    dplyr::count(
      Pathway,
      Gene,
      name = "N_models"
    ) %>%
    dplyr::mutate(
      Total_models = N_successful_models,
      Model_fraction =
        N_models / Total_models,
      Present_in_all_models =
        N_models == Total_models
    ) %>%
    dplyr::arrange(
      Pathway,
      dplyr::desc(N_models),
      Gene
    )

  readr::write_csv(
    membership_consistency_2C,
    file.path(
      out,
      "Fig2C_gene_membership_consistency.csv"
    )
  )

  common_genes_2C <- membership_consistency_2C %>%
    dplyr::filter(
      Present_in_all_models
    )

  readr::write_csv(
    common_genes_2C,
    file.path(
      out,
      "Fig2C_common_genes_across_models.csv"
    )
  )

  # ============================================================
  # 13. SAFE SPEARMAN CORRELATION FUNCTION
  # 14. MODEL-SPECIFIC DESCRIPTIVE CORRELATIONS
  # ============================================================

  cor_2C <- z2C %>%
    dplyr::group_by(Model) %>%
    dplyr::summarise(
      N = dplyr::n(),
      N_Control =
        sum(Treatment == "Control"),
      N_BI =
        sum(Treatment == "BI inhibitor"),
      N_PZ =
        sum(Treatment == "Poziotinib"),
      N_OXPHOS =
        dplyr::first(N_OXPHOS),
      N_FAO =
        dplyr::first(N_FAO),
      Rho = safe_spearman(
        OXPHOS_centered,
        FAO_centered
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      Label = ifelse(
        is.finite(Rho),
        sprintf(
          "\u03c1 = %.2f; n = %d",
          Rho,
          N
        ),
        sprintf(
          "\u03c1 unavailable; n = %d",
          N
        )
      )
    )

  # ============================================================
  # 15. SECONDARY WITHIN-TREATMENT-GROUP ASSOCIATION
  # ============================================================
  # Evaluates residual associations after subtracting each
  # experimental group's mean pathway score.
  #
  # This is descriptive, not a formal covariate-adjusted
  # or longitudinal inferential analysis.
  # ============================================================

  within_group_2C <- z2C %>%
    dplyr::group_by(
      Dataset,
      Model,
      Group
    ) %>%

    # Singleton groups cannot contribute within-group variation

    dplyr::filter(
      dplyr::n() >= 2
    ) %>%
    dplyr::mutate(
      OXPHOS_resid =
        OXPHOS_centered -

        mean(OXPHOS_centered),
      FAO_resid =
        FAO_centered -

        mean(FAO_centered)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(Model) %>%
    dplyr::summarise(
      N_within_group =
        dplyr::n(),
      N_groups =
        dplyr::n_distinct(Group),
      Rho_within_group = safe_spearman(
        OXPHOS_resid,
        FAO_resid
      ),
      .groups = "drop"
    )

  # ============================================================
  # 16. TREATMENT-SPECIFIC DESCRIPTIVE ASSOCIATIONS
  # ============================================================

  cor_treatment_2C <- z2C %>%
    dplyr::group_by(
      Model,
      Treatment
    ) %>%
    dplyr::summarise(
      N = dplyr::n(),
      Rho = safe_spearman(
        OXPHOS_centered,
        FAO_centered
      ),
      .groups = "drop"
    )

  readr::write_csv(
    cor_treatment_2C,
    file.path(
      out,
      "Fig2C_treatment_specific_correlations.csv"
    )
  )

  # ============================================================
  # 17. COMBINE CORRELATION RESULTS
  # ============================================================

  cor_summary_2C <- cor_2C %>%
    dplyr::left_join(
      within_group_2C,
      by = "Model"
    )

  readr::write_csv(
    cor_summary_2C,
    file.path(
      out,
      "Fig2C_OXPHOS_FAO_correlations.csv"
    )
  )

  print(
    cor_summary_2C,
    n = Inf,
    width = Inf
  )

  # ============================================================
  # 18. CALCULATE TREATMENT-GROUP MEAN SCORES
  # ============================================================

  group_summary_2C <- z2C %>%
    dplyr::group_by(
      Dataset,
      Model,
      Group,
      Treatment,
      Time
    ) %>%
    dplyr::summarise(
      N = dplyr::n(),
      Mean_OXPHOS =
        mean(OXPHOS_centered),
      SD_OXPHOS =
        stats::sd(OXPHOS_centered),
      Mean_FAO =
        mean(FAO_centered),
      SD_FAO =
        stats::sd(FAO_centered),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      SE_OXPHOS =
        SD_OXPHOS / sqrt(N),
      SE_FAO =
        SD_FAO / sqrt(N),
      Quadrant = dplyr::case_when(
        Mean_OXPHOS < 0 &
          Mean_FAO > 0 ~
          "OXPHOS lower / FAO higher",
        Mean_OXPHOS > 0 &
          Mean_FAO > 0 ~
          "OXPHOS higher / FAO higher",
        Mean_OXPHOS < 0 &
          Mean_FAO < 0 ~
          "OXPHOS lower / FAO lower",
        Mean_OXPHOS > 0 &
          Mean_FAO < 0 ~
          "OXPHOS higher / FAO lower",
        TRUE ~ "On reference axis"
      )
    )

  readr::write_csv(
    group_summary_2C,
    file.path(
      out,
      "Fig2C_treatment_group_scores.csv"
    )
  )

  # ============================================================
  # 19. GENERATE COMPACT FIGURE CAPTION
  # ============================================================

  overlap_caption <- switch(
    OVERLAP_MODE,
    "OXPHOS_only" =
      "Shared genes excluded from OXPHOS only.",
    "both" =
      "Shared genes excluded from both pathways.",
    "none" =
      "Shared pathway genes retained."
  )

  figure_caption_2C <- paste0(
    "Individual biological samples. ",
    "Gene-wise standardized VST expression scores centered ",
    "relative to available model-specific controls. ",
    overlap_caption,
    " \u03c1, descriptive Spearman correlation."
  )

  # Explicitly disclose any omitted models

  if (nrow(failed_models_2C)) {

    figure_caption_2C <- paste0(
      figure_caption_2C,
      " Models omitted: ",
      paste(
        failed_models_2C$Model,
        collapse = ", "
      ),
      "."
    )
  }

  figure_caption_2C <- stringr::str_wrap(
    figure_caption_2C,
    width = 175
  )

  # ============================================================
  # 20. PUBLICATION-READY SCATTER PLOT
  # ============================================================

  p2C <- ggplot(
    z2C,
    aes(
      x = OXPHOS_centered,
      y = FAO_centered,
      colour = Treatment
    )
  ) +

    # ----------------------------------------------------------
  # Reference lines
  # ----------------------------------------------------------

  geom_hline(
    yintercept = 0,
    colour = "#B5B5B5",
    linetype = "dashed",
    linewidth = 0.5
  ) +
    geom_vline(
      xintercept = 0,
      colour = "#B5B5B5",
      linetype = "dashed",
      linewidth = 0.5
    ) +

    # ----------------------------------------------------------
  # Individual biological samples
  # ----------------------------------------------------------

  geom_point(
    size = POINT_SIZE,
    alpha = POINT_ALPHA,
    shape = 16
  ) +

    # ----------------------------------------------------------
  # Model-specific descriptive correlation annotation
  # ----------------------------------------------------------

  geom_text(
    data = cor_2C,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.08,
    vjust = 1.4,
    size = CORRELATION_FONT,
    colour = "#303B45"
  ) +

    # ----------------------------------------------------------
  # Experimental model facets
  # ----------------------------------------------------------

  facet_wrap(
    ~Model,
    ncol = length(model_order_2C),
    nrow = 1,
    scales = "fixed",
    drop = TRUE
  ) +

    # ----------------------------------------------------------
  # Treatment colors
  # ----------------------------------------------------------

  scale_colour_manual(
    values = drug_colors_2C,
    breaks = c(
      "Control",
      "BI inhibitor",
      "Poziotinib"
    ),
    drop = TRUE
  ) +

    # ----------------------------------------------------------
  # Axis formatting
  # ----------------------------------------------------------

  scale_x_continuous(
    expand = expansion(
      mult = c(0.10, 0.10)
    )
  ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.10, 0.25)
      )
    ) +

    # ----------------------------------------------------------
  # Legend appearance
  # ----------------------------------------------------------

  guides(
    colour = guide_legend(
      nrow = 1,
      override.aes = list(
        size = 4,
        alpha = 1,
        shape = 16
      )
    )
  ) +

    # ----------------------------------------------------------
  # Global manuscript theme
  # ----------------------------------------------------------

  base_theme +

    # ----------------------------------------------------------
  # Figure-specific theme matching Figure 2A
  # ----------------------------------------------------------

  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),

    # White background

    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),

    # Remove grey facet boxes

    strip.background = element_blank(),

    # Model headings

    strip.text = element_text(
      size = MODEL_FONT,
      face = "plain",
      colour = "#20252A",
      margin = margin(b = 6)
    ),

    # Light grey panel borders

    panel.border = element_rect(
      fill = NA,
      colour = "#B5B5B5",
      linewidth = 0.65
    ),

    # No gridlines

    panel.grid = element_blank(),

    # Panel spacing

    panel.spacing.x = grid::unit(
      0.45,
      "cm"
    ),
    panel.spacing.y = grid::unit(
      0,
      "cm"
    ),

    # Axis labels

    axis.text.x = element_text(
      size = AXIS_FONT,
      colour = "#303030"
    ),
    axis.text.y = element_text(
      size = AXIS_FONT,
      colour = "#303030"
    ),

    # Axis titles

    axis.title.x = element_text(
      size = AXIS_TITLE_FONT,
      face = "plain",
      margin = margin(t = 8)
    ),
    axis.title.y = element_text(
      size = AXIS_TITLE_FONT,
      face = "plain",
      margin = margin(r = 8)
    ),

    # Axis ticks

    axis.ticks = element_line(
      colour = "#555555",
      linewidth = 0.4
    ),
    axis.ticks.length = grid::unit(
      1.5,
      "mm"
    ),

    # Legend

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.justification = "center",
    legend.title = element_blank(),
    legend.text = element_text(
      size = LEGEND_FONT,
      colour = "#20252A"
    ),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.key.width = grid::unit(
      0.6,
      "cm"
    ),

    # Figure caption

    plot.caption = element_text(
      size = CAPTION_FONT,
      hjust = 0,
      lineheight = 1.1,
      colour = "#444444",
      margin = margin(t = 6)
    ),
    plot.caption.position = "plot",

    # Outer margins

    plot.margin = margin(
      t = 8,
      r = 10,
      b = 8,
      l = 8
    )
  ) +
    labs(
      title = NULL,
      subtitle = NULL,
      x = "OXPHOS score",
      y = "FAO score",
      colour = NULL,
      caption = figure_caption_2C
    )

  # ============================================================
  # 21. SAVE PUBLICATION-READY FIGURE
  # ============================================================

  write_panel_data(z2C, "Fig2C_OXPHOS_FAO_association")

  # Explicit vector PDF output (base PDF device; no Cairo dependency)
  save_pdf(
    filename = file.path(plot_dir, "Fig2C_OXPHOS_FAO_association.pdf"),
    plot = p2C,
    device = "pdf",
    width = W,
    height = H,
    units = "in",
    bg = "white"
  )

  # ============================================================
  # 22. PRINT FINAL ANALYSIS SUMMARY
  # ============================================================

  message(
    "\n=================================================="
  )

  message(
    "FIGURE 2C ANALYSIS COMPLETE"
  )

  message(
    "=================================================="
  )

  message(
    "Successfully scored models: ",
    length(successful_results_2C),
    " / ",
    nrow(design_2C)
  )

  message(
    "Total scored samples: ",
    nrow(z2C)
  )

  message(
    "Overlap strategy: ",
    OVERLAP_MODE
  )

  message(
    "Minimum required genes: ",
    MIN_SCORE_GENES
  )

  message(
    "Preferred minimum genes: ",
    PREFERRED_SCORE_GENES
  )

  message(
    "Output directory: ",
    out
  )

  message(
    "==================================================\n"
  )

  # Display figure in RStudio

  preview_plot(p2C)
  # ============================================================
  # END OF FIGURE 2C
  # ============================================================

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
