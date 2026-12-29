# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig3C"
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
  # FIGURE 3C
  # Sample-level mitochondrial–cytosolic translational coordination
  # ============================================================
  #
  # Shared dependencies are loaded automatically by the panel entry point.
  #
  # Analysis:
  #   1. Load original DESeq2 objects
  #   2. Calculate variance-stabilized expression
  #   3. Resolve duplicated gene symbols
  #   4. Match mitochondrial and cytosolic translation pathway genes
  #   5. Audit pathway coverage
  #   6. Remove overlapping pathway genes
  #   7. Calculate sample-level expression scores
  #   8. Center scores relative to available controls
  #   9. Calculate model-specific descriptive correlations
  #  10. Generate publication-ready scatter plots
  #
  # No DESeq2 differential expression or fgsea recalculation.
  # ============================================================

  # Shared dependencies are loaded automatically by the panel entry point.
  # All parameters are local to this function; Fig2C objects are untouched.
  # No use of Fig3B selected genes. Scores use fixed full GMT membership.
  run_fig3C <- function(MIN_SCORE_GENES = 3L,
                        PREFERRED_SCORE_GENES = 10L,
                        OVERLAP_MODE = "both",
                        ALLOW_PARTIAL_MODELS = TRUE,
                        W = 2.5, H = 10) {
    for (nm in c("canon", "get_gmt")) {
      if (!exists(nm, mode = "function", inherits = TRUE)) stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    for (nm in c("meta", "de_dir", "out", "base_theme")) {
      if (!exists(nm, inherits = TRUE)) stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    # ============================================================
    # 1. ANALYSIS PARAMETERS
    # ============================================================
    # Match the mechanistic gene sets used in Figures 3A and 3B.
    # Each unique gene is counted once per module, irrespective of
    # leading-edge status or differential expression. Larger component
    # gene sets may contribute more genes to the union score.
    MT_TRANSLATION_PATHS <- c(
      "OXPHOS: MT-Ribosome Subunits: Small",
      "OXPHOS: MT-Ribosome Subunits: Large",
      "OXPHOS: MT-Ribosome: Biogenesis/Assembly"
    )
    CYTO_TRANSLATION_PATHS <- c(
      "Cyto-Ribosome: Subunits: 40S",
      "Cyto-Ribosome: Subunits: 60S",
      "Cyto-Ribosome: Biogenesis: 40S",
      "Cyto-Ribosome: Biogenesis: 60S"
    )
    # MIN_SCORE_GENES: minimum number of genes for scoring.
    # PREFERRED_SCORE_GENES: warn below this gene count.
    # ------------------------------------------------------------
    # Shared gene handling
    # ------------------------------------------------------------
    #
    # "MT_TRANSLATION_only":
    #   Remove shared genes from MT_TRANSLATION.
    #   Preserve the complete CYTO_TRANSLATION gene set.
    #
    # "both" (primary):
    #   Remove shared genes from both signatures.
    #
    # "none":
    #   Retain shared genes in both pathways.
    #   Useful for sensitivity analysis.
    #
    # ------------------------------------------------------------
    stopifnot(
      MIN_SCORE_GENES >= 1, PREFERRED_SCORE_GENES >= MIN_SCORE_GENES,
      W > 0, H > 0,
      OVERLAP_MODE %in% c(
        "MT_TRANSLATION_only",
        "both",
        "none"
      )
    )
    # Continue processing other models if one model fails.
    # Failed models are reported and exported.
    # ============================================================
    # 2. PUBLICATION-READY FORMATTING
    # ============================================================
    POINT_SIZE <- 3.2
    POINT_ALPHA <- 0.90
    AXIS_FONT <- 10
    AXIS_TITLE_FONT <- 12
    MODEL_FONT <- 11
    LEGEND_FONT <- 10
    CORRELATION_FONT <- 3.2
    CAPTION_FONT <- 8
    # Match treatment colors from Figure 2A
    drug_colors_3C <- c(
      "Control" = "#9CA3AF",
      "BI inhibitor" = "#315A94",
      "Poziotinib" = "#CB9867"
    )
    # Match experimental model ordering from Figure 2A
    model_order_3C <- c(
      "NCI-H2170-YVMA",
      "NCI-H1781",
      "AU565",
      "OE19",
      "CTG-2534"
    )
    # ============================================================
    # 3. IDENTIFY ELIGIBLE HUMAN EXPERIMENTAL MODELS
    # ============================================================
    # Build the original GMT membership once (human models only).
    pathway_spec_3C <- tibble::tibble(
      Pathway = c(MT_TRANSLATION_PATHS, CYTO_TRANSLATION_PATHS),
      Biology = c(rep("Mitochondrial translation", length(MT_TRANSLATION_PATHS)),
                  rep("Cytosolic translation", length(CYTO_TRANSLATION_PATHS)))
    ) %>% dplyr::mutate(Key = canon(Pathway))
    stopifnot(!anyDuplicated(pathway_spec_3C$Key))
    gs_3C <- get_gmt("Human")
    missing_sets_3C <- setdiff(pathway_spec_3C$Key, names(gs_3C))
    if (length(missing_sets_3C)) {
      stop("Missing required human GMT pathways: ", paste(missing_sets_3C, collapse = "; "))
    }
    pathway_membership_3C <- purrr::map_dfr(seq_len(nrow(pathway_spec_3C)), function(i) {
      genes <- unique(toupper(trimws(gs_3C[[pathway_spec_3C$Key[i]]])))
      genes <- genes[!is.na(genes) & nzchar(genes)]
      if (!length(genes)) stop("Empty GMT pathway: ", pathway_spec_3C$Pathway[i])
      tibble::tibble(Pathway = pathway_spec_3C$Pathway[i],
                     Biology = pathway_spec_3C$Biology[i], Gene = genes)
    }) %>% dplyr::distinct()
    signature_genes_3C <- split(pathway_membership_3C$Gene, pathway_membership_3C$Biology)
    signature_genes_3C <- lapply(signature_genes_3C, function(g) sort(unique(g)))
    readr::write_csv(pathway_membership_3C,
                     file.path(out, "Fig3C_complete_GMT_pathway_membership.csv"))
    design_3C <- meta %>%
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
    if (!nrow(design_3C)) {
      stop("No eligible human experimental models.")
    }
    print(design_3C, n = Inf)
    # ============================================================
    # 4. SAMPLE-LEVEL PATHWAY SCORING FUNCTION
    # ============================================================
    score_mt_cyto_3C <- function(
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
      # These fixed gene sets were assembled before examining the scores.
      mt_gmt <- signature_genes_3C[["Mitochondrial translation"]]
      cyto_gmt <- signature_genes_3C[["Cytosolic translation"]]
      # ----------------------------------------------------------
      # I. Match pathway genes before variance filtering
      # ----------------------------------------------------------
      mt_mapped <- intersect(
        mt_gmt,
        ids$Gene_key
      )
      cyto_mapped <- intersect(
        cyto_gmt,
        ids$Gene_key
      )
      # ----------------------------------------------------------
      # J. Match pathway genes after variance filtering
      # ----------------------------------------------------------
      mt_matched <- intersect(
        mt_gmt,
        rownames(Vz)
      )
      cyto_matched <- intersect(
        cyto_gmt,
        rownames(Vz)
      )
      # ----------------------------------------------------------
      # K. Identify overlapping pathway genes
      # ----------------------------------------------------------
      shared_genes <- intersect(
        mt_matched,
        cyto_matched
      )
      # Initialize final pathway memberships
      mt_genes <- mt_matched
      cyto_genes <- cyto_matched
      # ----------------------------------------------------------
      # L. Remove overlapping genes
      # ----------------------------------------------------------
      if (OVERLAP_MODE == "MT_TRANSLATION_only") {
        # Preserve the complete cytosolic translation signature.
        # Remove overlapping genes from mitochondrial translation.
        mt_genes <- setdiff(
          mt_matched,
          shared_genes
        )
        cyto_genes <- cyto_matched
      } else if (OVERLAP_MODE == "both") {
        # Remove overlapping genes from both pathways
        mt_genes <- setdiff(
          mt_matched,
          shared_genes
        )
        cyto_genes <- setdiff(
          cyto_matched,
          shared_genes
        )
      } else if (OVERLAP_MODE == "none") {
        # Retain shared genes in both pathways
        mt_genes <- mt_matched
        cyto_genes <- cyto_matched
      }
      # Confirm scoring signatures do not overlap
      # when overlap removal has been requested
      if (OVERLAP_MODE != "none") {
        stopifnot(
          length(
            intersect(mt_genes, cyto_genes)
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
          "Mitochondrial translation",
          "Cytosolic translation"
        ),
        GMT_genes = c(
          length(mt_gmt),
          length(cyto_gmt)
        ),
        Mapped_genes = c(
          length(mt_mapped),
          length(cyto_mapped)
        ),
        Variable_genes = c(
          length(mt_matched),
          length(cyto_matched)
        ),
        Shared_genes = length(shared_genes),
        Final_genes = c(
          length(mt_genes),
          length(cyto_genes)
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
        "Mitochondrial translation final genes: ",
        length(mt_genes)
      )
      message(
        "Cytosolic translation final genes: ",
        length(cyto_genes)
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
            "Fig3C_",
            stem,
            "_pathway_coverage.csv"
          )
        )
      )
      # ==========================================================
      # N. EXACT GENE MEMBERSHIP AUDIT
      # ==========================================================
      gene_audit <- dplyr::bind_rows(
        # Mitochondrial translation membership
        tibble::tibble(
          Pathway = "Mitochondrial translation",
          Gene = mt_gmt,
          Mapped = mt_gmt %in% mt_mapped,
          Variable = mt_gmt %in% mt_matched,
          Shared = mt_gmt %in% shared_genes,
          Included = mt_gmt %in% mt_genes
        ),
        # Cytosolic translation membership
        tibble::tibble(
          Pathway = "Cytosolic translation",
          Gene = cyto_gmt,
          Mapped = cyto_gmt %in% cyto_mapped,
          Variable = cyto_gmt %in% cyto_matched,
          Shared = cyto_gmt %in% shared_genes,
          Included = cyto_gmt %in% cyto_genes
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
            "Fig3C_",
            stem,
            "_gene_audit.csv"
          )
        )
      )
      # Component-level coverage: a large union must not obscure a missing
      # ribosomal subunit or biogenesis gene set.
      component_coverage <- pathway_membership_3C %>%
        dplyr::left_join(
          gene_audit %>% dplyr::select(Biology = Pathway, Gene, Mapped, Variable, Shared, Included),
          by = c("Biology", "Gene")
        ) %>%
        dplyr::group_by(Biology, Pathway) %>%
        dplyr::summarise(
          GMT_genes = dplyr::n_distinct(Gene),
          Mapped_genes = sum(Mapped),
          Variable_genes = sum(Variable),
          Shared_genes = sum(Shared),
          Final_genes = sum(Included),
          .groups = "drop"
        ) %>% dplyr::mutate(Dataset = accession, Model = model, Species = sp,
                           Final_coverage = Final_genes / GMT_genes)
      readr::write_csv(component_coverage,
                       file.path(out, paste0("Fig3C_", stem, "_component_coverage.csv")))
      if (any(component_coverage$Final_genes == 0)) {
        warning(model, ": at least one component pathway has no scoring genes; inspect component coverage.")
      }
      # ==========================================================
      # O. VALIDATE PATHWAY GENE COUNTS
      # ==========================================================
      if (
        length(mt_genes) < MIN_SCORE_GENES ||
        length(cyto_genes) < MIN_SCORE_GENES
      ) {
        failure_reason <- paste0(
          "Insufficient matched pathway genes: ",
          model,
          "; mitochondrial translation = ", length(mt_genes),
          "; cytosolic translation = ", length(cyto_genes),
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
            gene_audit = gene_audit,
            component_coverage = component_coverage
          )
        )
      }
      # ----------------------------------------------------------
      # Warn about small pathway signatures
      # ----------------------------------------------------------
      if (
        length(mt_genes) < PREFERRED_SCORE_GENES ||
        length(cyto_genes) < PREFERRED_SCORE_GENES
      ) {
        warning(
          model,
          ": small pathway signature. ",
          "Mitochondrial translation = ", length(mt_genes),
          "; cytosolic translation = ", length(cyto_genes),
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
          MT_TRANSLATION_score = colMeans(
            Vz[
              mt_genes,
              Sample_id,
              drop = FALSE
            ]
          ),
          CYTO_TRANSLATION_score = colMeans(
            Vz[
              cyto_genes,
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
          N_MT_TRANSLATION = length(mt_genes),
          N_CYTO_TRANSLATION = length(cyto_genes),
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
      control_mt_mean <- mean(
        ctrl$MT_TRANSLATION_score
      )
      control_cyto_mean <- mean(
        ctrl$CYTO_TRANSLATION_score
      )
      scores <- scores %>%
        dplyr::mutate(
          MT_TRANSLATION_centered =
            MT_TRANSLATION_score - control_mt_mean,
          CYTO_TRANSLATION_centered =
            CYTO_TRANSLATION_score - control_cyto_mean,
          N_control = nrow(ctrl)
        )
      stopifnot(
        all(is.finite(scores$MT_TRANSLATION_centered)),
        all(is.finite(scores$CYTO_TRANSLATION_centered))
      )
      # ----------------------------------------------------------
      # R. Save exact final scoring membership
      # ----------------------------------------------------------
      membership <- dplyr::bind_rows(
        tibble::tibble(
          Pathway = "Mitochondrial translation",
          Gene = mt_genes
        ),
        tibble::tibble(
          Pathway = "Cytosolic translation",
          Gene = cyto_genes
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
        gene_audit = gene_audit,
        component_coverage = component_coverage
      )
    }
    # ============================================================
    # 5. SAFE MODEL SCORING WRAPPER
    # ============================================================
    # Prevent one failed experimental model from terminating
    # the complete analysis.
    # ============================================================
    score_mt_cyto_3C_safe <- function(
        accession,
        model,
        sp
    ) {
      tryCatch(
        score_mt_cyto_3C(
          accession = accession,
          model = model,
          sp = sp
        ),
        error = function(e) {
          reason <- conditionMessage(e)
          warning(
            "Figure 3C model failed: ",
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
            gene_audit = NULL,
            component_coverage = NULL
          )
        }
      )
    }
    # ============================================================
    # 6. RUN SAMPLE-LEVEL SCORING ACROSS HUMAN MODELS
    # ============================================================
    score_results_3C <- purrr::pmap(
      list(
        design_3C$Dataset,
        design_3C$Model,
        design_3C$Species
      ),
      score_mt_cyto_3C_safe
    )
    # ============================================================
    # 7. EXPORT MODEL PROCESSING STATUS
    # ============================================================
    status_3C <- purrr::map_dfr(
      score_results_3C,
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
      status_3C,
      n = Inf,
      width = Inf
    )
    readr::write_csv(
      status_3C,
      file.path(
        out,
        "Fig3C_model_processing_status.csv"
      )
    )
    failed_models_3C <- status_3C %>%
      dplyr::filter(
        Status != "Success"
      )
    readr::write_csv(
      failed_models_3C,
      file.path(
        out,
        "Fig3C_failed_models.csv"
      )
    )
    # ============================================================
    # 8. COMBINE PATHWAY COVERAGE AUDITS
    # ============================================================
    # Combine results from the current analysis only.
    # Avoid accidentally importing stale files from prior runs.
    # ============================================================
    coverage_all_3C <- purrr::map_dfr(
      score_results_3C,
      "coverage"
    )
    if (nrow(coverage_all_3C)) {
      readr::write_csv(
        coverage_all_3C,
        file.path(
          out,
          "Fig3C_ALL_pathway_coverage.csv"
        )
      )
      print(
        coverage_all_3C %>%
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
    gene_audit_all_3C <- purrr::map_dfr(
      score_results_3C,
      "gene_audit"
    )
    if (nrow(gene_audit_all_3C)) {
      readr::write_csv(
        gene_audit_all_3C,
        file.path(
          out,
          "Fig3C_ALL_gene_audit.csv"
        )
      )
    }
    # Combine component-level audits from this run only.
    component_coverage_all_3C <- purrr::map_dfr(score_results_3C, "component_coverage")
    if (nrow(component_coverage_all_3C)) {
      readr::write_csv(component_coverage_all_3C,
                       file.path(out, "Fig3C_ALL_component_coverage.csv"))
    }
    # ============================================================
    # 9. COMBINE SUCCESSFULLY SCORED SAMPLES
    # ============================================================
    successful_results_3C <- purrr::keep(
      score_results_3C,
      function(x) {
        identical(
          x$status,
          "Success"
        )
      }
    )
    if (!length(successful_results_3C)) {
      stop(
        "No experimental models could be scored. ",
        "Inspect Fig3C_ALL_pathway_coverage.csv and ",
        "Fig3C_model_processing_status.csv."
      )
    }
    if (nrow(failed_models_3C)) {
      warning(
        "Figure 3C excludes the following models: ",
        paste(
          failed_models_3C$Model,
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
    z3C <- purrr::map_dfr(
      successful_results_3C,
      "scores"
    )
    # Combine gene memberships
    gene_membership_3C <- purrr::map_dfr(
      successful_results_3C,
      "membership"
    )
    # ============================================================
    # 10. STANDARDIZE MODEL AND TREATMENT ORDER
    # ============================================================
    z3C <- z3C %>%
      dplyr::mutate(
        Model = stringr::str_replace_all(
          Model,
          "[\u2013\u2212]",
          "-"
        ),
        Model = factor(
          Model,
          levels = model_order_3C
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
    if (anyNA(z3C$Model)) {
      stop(
        "Unexpected model name in Figure 3C. ",
        "Update model_order_3C."
      )
    }
    stopifnot(
      !anyDuplicated(
        z3C[
          c("Dataset", "Model", "Sample_id")
        ]
      )
    )
    # Do not silently pool independent datasets
    # under the same experimental model name.
    if (
      nrow(
        dplyr::distinct(
          z3C,
          Dataset,
          Model
        )
      ) != dplyr::n_distinct(z3C$Model)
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
      gene_membership_3C,
      file.path(
        out,
        "Fig3C_pathway_gene_membership.csv"
      )
    )
    # Save individual sample scores
    readr::write_csv(
      z3C,
      file.path(
        out,
        "Fig3C_ALL_sample_scores.csv"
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
        gene_membership_3C,
        Dataset,
        Model
      )
    )
    membership_consistency_3C <- gene_membership_3C %>%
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
      membership_consistency_3C,
      file.path(
        out,
        "Fig3C_gene_membership_consistency.csv"
      )
    )
    common_genes_3C <- membership_consistency_3C %>%
      dplyr::filter(
        Present_in_all_models
      )
    readr::write_csv(
      common_genes_3C,
      file.path(
        out,
        "Fig3C_common_genes_across_models.csv"
      )
    )
    # ============================================================
    # 13. SAFE SPEARMAN CORRELATION FUNCTION
    # 14. MODEL-SPECIFIC DESCRIPTIVE CORRELATIONS
    # ============================================================
    cor_3C <- z3C %>%
      dplyr::group_by(Model) %>%
      dplyr::summarise(
        N = dplyr::n(),
        N_Control =
          sum(Treatment == "Control"),
        N_BI =
          sum(Treatment == "BI inhibitor"),
        N_PZ =
          sum(Treatment == "Poziotinib"),
        N_MT_TRANSLATION =
          dplyr::first(N_MT_TRANSLATION),
        N_CYTO_TRANSLATION =
          dplyr::first(N_CYTO_TRANSLATION),
        Rho = safe_spearman(
          MT_TRANSLATION_centered,
          CYTO_TRANSLATION_centered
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
        ),
        Plot_label = ifelse(
          is.finite(Rho),
          sprintf("paste(rho == %.2f, '; n = %d')", Rho, N),
          sprintf("paste('rho unavailable; n = %d')", N)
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
    within_group_3C <- z3C %>%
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
        MT_TRANSLATION_resid =
          MT_TRANSLATION_centered -
          mean(MT_TRANSLATION_centered),
        CYTO_TRANSLATION_resid =
          CYTO_TRANSLATION_centered -
          mean(CYTO_TRANSLATION_centered)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::group_by(Model) %>%
      dplyr::summarise(
        N_within_group =
          dplyr::n(),
        N_groups =
          dplyr::n_distinct(Group),
        Rho_within_group = safe_spearman(
          MT_TRANSLATION_resid,
          CYTO_TRANSLATION_resid
        ),
        .groups = "drop"
      )
    # ============================================================
    # 16. TREATMENT-SPECIFIC DESCRIPTIVE ASSOCIATIONS
    # ============================================================
    cor_treatment_3C <- z3C %>%
      dplyr::group_by(
        Model,
        Treatment
      ) %>%
      dplyr::summarise(
        N = dplyr::n(),
        Rho = safe_spearman(
          MT_TRANSLATION_centered,
          CYTO_TRANSLATION_centered
        ),
        .groups = "drop"
      )
    readr::write_csv(
      cor_treatment_3C,
      file.path(
        out,
        "Fig3C_treatment_specific_correlations.csv"
      )
    )
    # ============================================================
    # 17. COMBINE CORRELATION RESULTS
    # ============================================================
    cor_summary_3C <- cor_3C %>%
      dplyr::left_join(
        within_group_3C,
        by = "Model"
      )
    readr::write_csv(
      cor_summary_3C,
      file.path(
        out,
        "Fig3C_MT_CYTO_translation_correlations.csv"
      )
    )
    print(
      cor_summary_3C,
      n = Inf,
      width = Inf
    )
    # ============================================================
    # 18. CALCULATE TREATMENT-GROUP MEAN SCORES
    # ============================================================
    group_summary_3C <- z3C %>%
      dplyr::group_by(
        Dataset,
        Model,
        Group,
        Treatment,
        Time
      ) %>%
      dplyr::summarise(
        N = dplyr::n(),
        Mean_MT_TRANSLATION =
          mean(MT_TRANSLATION_centered),
        SD_MT_TRANSLATION =
          stats::sd(MT_TRANSLATION_centered),
        Mean_CYTO_TRANSLATION =
          mean(CYTO_TRANSLATION_centered),
        SD_CYTO_TRANSLATION =
          stats::sd(CYTO_TRANSLATION_centered),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        SE_MT_TRANSLATION =
          SD_MT_TRANSLATION / sqrt(N),
        SE_CYTO_TRANSLATION =
          SD_CYTO_TRANSLATION / sqrt(N),
        Quadrant = dplyr::case_when(
          Mean_MT_TRANSLATION < 0 &
            Mean_CYTO_TRANSLATION > 0 ~
            "MT lower / cytosolic higher",
          Mean_MT_TRANSLATION > 0 &
            Mean_CYTO_TRANSLATION > 0 ~
            "MT higher / cytosolic higher",
          Mean_MT_TRANSLATION < 0 &
            Mean_CYTO_TRANSLATION < 0 ~
            "MT lower / cytosolic lower",
          Mean_MT_TRANSLATION > 0 &
            Mean_CYTO_TRANSLATION < 0 ~
            "MT higher / cytosolic lower",
          TRUE ~ "On reference axis"
        )
      )
    readr::write_csv(
      group_summary_3C,
      file.path(
        out,
        "Fig3C_treatment_group_scores.csv"
      )
    )
    # ============================================================
    # 19. GENERATE COMPACT FIGURE CAPTION
    # ============================================================
    overlap_caption <- switch(
      OVERLAP_MODE,
      "MT_TRANSLATION_only" =
        "Shared genes excluded from mitochondrial translation only.",
      "both" =
        "Shared genes excluded from both signatures.",
      "none" =
        "Shared pathway genes retained."
    )
    figure_caption_3C <- paste0(
      "Individual samples; scores use unique genes from curated ribosomal subunit and biogenesis sets. ",
      "Gene-wise standardized VST expression scores centered ",
      "relative to available model-specific controls. ",
      overlap_caption,
      " rho, descriptive Spearman correlation."
    )
    # Explicitly disclose any omitted models
    if (nrow(failed_models_3C)) {
      figure_caption_3C <- paste0(
        figure_caption_3C,
        " Models omitted: ",
        paste(
          failed_models_3C$Model,
          collapse = ", "
        ),
        "."
      )
    }
    figure_caption_3C <- stringr::str_wrap(
      figure_caption_3C,
      width = floor(W * 16)
    )
    # ============================================================
    # 20. PUBLICATION-READY SCATTER PLOT
    # ============================================================
    p3C <- ggplot(
      z3C,
      aes(
        x = MT_TRANSLATION_centered,
        y = CYTO_TRANSLATION_centered,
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
      data = cor_3C,
      aes(
        x = -Inf,
        y = Inf,
        label = Plot_label
      ),
      parse = TRUE,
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
      ncol = 1,
      nrow = length(model_order_3C),
      scales = "fixed",
      drop = TRUE
    ) +
      # ----------------------------------------------------------
    # Treatment colors
    # ----------------------------------------------------------
    scale_colour_manual(
      values = drug_colors_3C,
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
    # guides(
    #   colour = guide_legend(
    #     nrow = 2,
    #     byrow = TRUE,
    #     override.aes = list(
    #       size = 3.5,
    #       alpha = 1,
    #       shape = 16
    #     )
    #   )
    # ) +
      guides(
        colour = guide_legend(
          nrow = 2,
          byrow = TRUE,
          override.aes = list(
            size = 3.5,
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
        0.35,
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
      # axis.title.x = element_text(
      #   size = AXIS_TITLE_FONT,
      #   face = "plain",
      #   margin = margin(t = 8)
      # ),
      axis.title.x = element_text(
        size = AXIS_TITLE_FONT,
        face = "plain",
        hjust = 0.5,
        lineheight = 0.95,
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
      # # Legend
      # legend.position = "bottom",
      # legend.direction = "horizontal",
      # legend.box = "horizontal",
      # legend.justification = "center",
      # legend.title = element_blank(),
      # legend.text = element_text(
      #   size = LEGEND_FONT,
      #   colour = "#20252A"
      # ),
      # legend.background = element_blank(),
      # legend.key = element_blank(),
      # legend.key.width = grid::unit(
      #   0.6,
      #   "cm"
      # ),
      # Compact wrapped legend
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.justification = "center",
      legend.title = element_blank(),
      legend.text = element_text(
        size = LEGEND_FONT,
        colour = "#20252A",
        lineheight = 0.9
      ),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.width = grid::unit(0.35, "cm"),
      legend.key.height = grid::unit(0.40, "cm"),
      legend.spacing.x = grid::unit(0.10, "cm"),
      legend.spacing.y = grid::unit(0.05, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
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
      # labs(
      #   title = NULL,
      #   subtitle = NULL,
      #   x = "Mitochondrial translation score",
      #   y = "Cytosolic translation score",
      #   colour = NULL,
      #   caption = figure_caption_3C
      # )
      labs(
        title = NULL,
        subtitle = NULL,
        x = "Mitochondrial\ntranslation score",
        y = "Cytosolic translation score",
        colour = NULL,
        caption = figure_caption_3C
      )
    # ============================================================
    # 21. SAVE PUBLICATION-READY FIGURE
    # ============================================================
    # Save the underlying plotting data (explicit devices below avoid Cairo).
    readr::write_csv(z3C, file.path(out, "Fig3C_MT_CYTO_translation_association_data.csv"))
    # Explicit vector PDF output (base PDF device; no Cairo dependency)
    save_pdf(
      filename = file.path(plot_dir, "Fig3C_MT_CYTO_translation_association_vertical.pdf"),
      plot = p3C,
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
      "FIGURE 3C ANALYSIS COMPLETE"
    )
    message(
      "=================================================="
    )
    message(
      "Successfully scored models: ",
      length(successful_results_3C),
      " / ",
      nrow(design_3C)
    )
    message(
      "Total scored samples: ",
      nrow(z3C)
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
    preview_plot(p3C)
    # Return data for subsequent figure panels and sensitivity analyses.
    invisible(list(plot = p3C, scores = z3C,
                   correlations = cor_summary_3C,
                   treatment_correlations = cor_treatment_3C,
                   group_summary = group_summary_3C,
                   coverage = coverage_all_3C,
                   component_coverage = component_coverage_all_3C,
                   membership = gene_membership_3C,
                   common_genes = common_genes_3C,
                   status = status_3C))
  }

  # Primary analysis; edit parameters here if required.
  fig3C <- run_fig3C()

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
