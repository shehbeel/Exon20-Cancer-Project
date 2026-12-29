# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig4D"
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
  # FIGURE 4D | MITRA and ER proteostasis in individual mouse tumors
  # Standalone extraction of Figure 4D from Fig4_publication_v3.R.
  # Shared dependencies are loaded automatically by the panel entry point.
  # No other Figure 4 panels, Hallmark GMT, DE or fgsea reruns needed.
  # ============================================================

  run_fig4D <- function(
      W = 5, H = 5,
      MIN_SCORE_GENES = 3L, PREFERRED_SCORE_GENES = 10L,
      REMOVE_SCORE_OVERLAP = TRUE,
      LABEL_SAMPLES = FALSE, MAKE_SUPPLEMENT = TRUE,
      POINT_SIZE = 3.1, CENTROID_SIZE = 5,
      MOUSE_GMT = NULL, DDS_FILE = NULL, MAPPING_FILE = NULL,
      ID = "Fig4D_MITRA_ER_sample_scores"
  ) {
    stopifnot(W > 0, H > 0, MIN_SCORE_GENES >= 1,
              PREFERRED_SCORE_GENES >= MIN_SCORE_GENES,
              POINT_SIZE > 0, CENTROID_SIZE > POINT_SIZE)
    for (pkg in c("DESeq2", "SummarizedExperiment", "dplyr", "readr",
                  "ggplot2", "tibble", "tidyr", "purrr", "stringr")) {
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Required package missing: ", pkg)
    }
    wr <- function(x, name) readr::write_csv(x, file.path(out, paste0(name, ".csv")))
    export <- function(p, name, dat, w, h) {
      save_pdf(file.path(plot_dir, paste0(name, ".pdf")), p,
                      device = "pdf", width = w, height = h, units = "in", bg = "white")
      wr(dat, paste0(name, "_data"))
    }

    # 1. Exact resistance model and source files.
    rmeta <- meta %>%
      dplyr::filter(Species == "Mouse", Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L) stop("Expected exactly one mouse Resistance vs TAK comparison; inspect meta.")
    accession <- rmeta$Dataset[[1]]
    model <- rmeta$Model[[1]]
    stem <- gsub("[^A-Za-z0-9_.-]+", "_", paste(accession, model, sep = "_"))
    if (is.null(DDS_FILE)) DDS_FILE <- file.path(de_dir, paste0(stem, "_DESeq2.rds"))
    if (is.null(MAPPING_FILE)) MAPPING_FILE <- file.path(de_dir, paste0(accession, "_gene_mapping.csv"))
    if (is.null(MOUSE_GMT)) {
      gene_dirs <- c(file.path(root_dir, "data", "genesets"), file.path(root_dir, "genesets"))
      candidates <- unlist(lapply(gene_dirs, function(x) file.path(x, c(
        "24_11.27_MT-SpaceBio_Pathways_Ms_Recent(1).gmt",
        "24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt"))), use.names = FALSE)
      available <- candidates[file.exists(candidates)]
      if (!length(available)) stop("Curated mouse GMT not found. Supply MOUSE_GMT = 'path/to/file.gmt'.")
      MOUSE_GMT <- available[1]
    }
    for (f in c(DDS_FILE, MAPPING_FILE, MOUSE_GMT)) {
      if (!file.exists(f)) stop("Required input not found: ", f)
    }
    wr(tibble::tibble(Dataset = accession, Model = model, DESeq2_file = DDS_FILE,
                      Gene_mapping = MAPPING_FILE, Curated_GMT = MOUSE_GMT,
                      Minimum_score_genes = MIN_SCORE_GENES,
                      Remove_ER_overlap = REMOVE_SCORE_OVERLAP), "Fig4D_inputs")
    message("Figure 4D model: ", model, " (", accession, ")")

    # 2. Prespecified signatures from v3, not selected by DE/leading edge.
    mitra_paths <- c("OXPHOS", "OXPHOS: MT-Ribosome", "Cyto-Ribosome: Biogenesis",
                     "Cytosolic Protein Import")
    er_path <- "UPR MT/ER: Target-Gene: UPR ER"
    paths <- c(mitra_paths, er_path)
    fields <- strsplit(readLines(MOUSE_GMT, warn = FALSE), "\t", fixed = TRUE)
    fields <- Filter(function(x) length(x) >= 2L && nzchar(trimws(x[1])), fields)
    if (!length(fields)) stop("No valid GMT rows: ", MOUSE_GMT)
    nm <- canon(vapply(fields, function(x) trimws(x[1]), character(1)))
    if (anyDuplicated(nm)) stop("Duplicate canonical GMT pathway names.")
    gmt <- setNames(lapply(fields, function(x) {
      g <- toupper(trimws(x[-c(1, 2)]))
      unique(g[!is.na(g) & nzchar(g)])
    }), nm)
    missing <- paths[!canon(paths) %in% names(gmt)]
    if (length(missing)) stop("Missing curated signature(s): ", paste(missing, collapse = "; "))
    original <- setNames(gmt[canon(paths)], paths)

    # 3. Original DESeq2 object and VST. No DE contrasts refitted.
    obj <- readRDS(DDS_FILE)
    mp <- readr::read_csv(MAPPING_FILE, col_types = readr::cols(.default = readr::col_character()),
                          show_col_types = FALSE)
    stopifnot(all(c("GeneID", "Gene") %in% names(mp)))
    V <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(obj, blind = FALSE))
    stopifnot(!is.null(rownames(V)), !is.null(colnames(V)), !anyDuplicated(rownames(V)),
              !anyDuplicated(colnames(V)))

    # 4. Resolve source IDs exactly as v3: exclude ambiguous IDs, retain
    #    highest mean-VST source ID for duplicated symbols (ties by ID).
    map_clean <- mp %>%
      dplyr::transmute(GeneID = as.character(GeneID), Gene = trimws(as.character(Gene))) %>%
      dplyr::filter(!is.na(GeneID), nzchar(GeneID), !is.na(Gene), nzchar(Gene)) %>%
      dplyr::mutate(Gene_key = toupper(Gene)) %>%
      dplyr::distinct(GeneID, Gene_key, .keep_all = TRUE)
    ambiguous <- map_clean %>% dplyr::count(GeneID, name = "N_symbols") %>% dplyr::filter(N_symbols > 1L)
    wr(ambiguous, "Fig4D_ambiguous_mapping_excluded")
    if (nrow(ambiguous)) warning("Excluding ", nrow(ambiguous), " ambiguous mapping IDs.")
    map_clean <- map_clean %>% dplyr::filter(!GeneID %in% ambiguous$GeneID)
    ids <- tibble::tibble(GeneID = rownames(V), Mean = rowMeans(V)) %>%
      dplyr::left_join(map_clean, by = "GeneID") %>%
      dplyr::filter(!is.na(Gene_key), nzchar(Gene_key), is.finite(Mean)) %>%
      dplyr::arrange(dplyr::desc(Mean), GeneID, Gene_key) %>%
      dplyr::distinct(Gene_key, .keep_all = TRUE)
    if (!nrow(ids)) stop("No mapped expression genes. Check GeneID format in mapping file.")
    stopifnot(!anyDuplicated(ids$GeneID), !anyDuplicated(ids$Gene_key))
    V <- V[ids$GeneID, , drop = FALSE]
    rownames(V) <- ids$Gene_key
    wr(ids, "Fig4D_retained_gene_mapping")

    # 5. Sample inventory and within-model gene-wise z scores.
    group_order <- c("Vehicle", "TAK", "TDM1", "Combo", "Resistance")
    group_colors <- c(Vehicle = "#9CA3AF", TAK = "#315A94", TDM1 = "#CB9867",
                      Combo = "#39856B", Resistance = "#AA4499")
    group_shapes <- c(Vehicle = 16, TAK = 17, TDM1 = 15, Combo = 18, Resistance = 19)
    cd <- as.data.frame(SummarizedExperiment::colData(obj))
    stopifnot("Group" %in% names(cd), all(colnames(V) %in% rownames(cd)))
    sample_inventory <- tibble::tibble(Sample_id = colnames(V), Group = as.character(cd[colnames(V), "Group"])) %>%
      dplyr::mutate(Included = Group %in% group_order)
    wr(sample_inventory, "Fig4D_sample_inventory")
    sm <- sample_inventory %>% dplyr::filter(Included) %>%
      dplyr::transmute(Sample_id, Group = factor(Group, levels = group_order))
    if (!all(group_order %in% as.character(sm$Group))) warning("One or more expected mouse groups missing.")
    if (!all(c("TAK", "Resistance") %in% as.character(sm$Group))) stop("Both TAK and Resistance samples required.")
    V <- V[, sm$Sample_id, drop = FALSE]
    Z <- t(scale(t(V)))
    Z <- Z[apply(Z, 1, function(x) all(is.finite(x))), , drop = FALSE]
    stopifnot(identical(colnames(Z), sm$Sample_id))
    if (!nrow(Z)) stop("No finite variable genes after standardization.")

    # 6. Retain full ER target set; remove shared genes from MITRA only.
    #    Overlap among MITRA components is retained, as in v3.
    matched <- lapply(original, intersect, y = rownames(Z))
    final <- matched
    if (REMOVE_SCORE_OVERLAP) {
      for (k in mitra_paths) final[[k]] <- setdiff(matched[[k]], matched[[er_path]])
    }
    audit <- purrr::map_dfr(paths, function(k) {
      tibble::tibble(Pathway = k, Gene = original[[k]],
                     Mapped = Gene %in% ids$Gene_key, Variable = Gene %in% matched[[k]],
                     Included = Gene %in% final[[k]],
                     Shared_with_ER = Gene %in% matched[[er_path]] & k %in% mitra_paths)
    })
    coverage <- tibble::tibble(Pathway = paths, GMT = as.integer(lengths(original)),
                               Mapped = vapply(original, function(g) sum(g %in% ids$Gene_key), integer(1)),
                               Variable = as.integer(lengths(matched)), Final = as.integer(lengths(final)),
                               Removed_overlap = Variable - Final)
    wr(audit, "Fig4D_gene_audit")
    wr(coverage, "Fig4D_signature_coverage")
    print(coverage, n = Inf, width = Inf)
    if (any(lengths(final) < MIN_SCORE_GENES)) {
      stop("Insufficient scoring genes: ", paste(paths[lengths(final) < MIN_SCORE_GENES], collapse = "; "),
           ". Inspect Fig4D_signature_coverage.csv; no incomplete MITRA composite calculated.")
    }
    if (any(lengths(final) < PREFERRED_SCORE_GENES)) warning("Small signature(s); inspect coverage.")

    # 7. Average standardized expression within each pathway. Equal weight
    #    across the four MITRA components, not a single pooled gene set.
    #    Zero = standardized origin across included samples, NOT vehicle mean.
    score <- function(gs) vapply(gs, function(g) colMeans(Z[g, , drop = FALSE]), numeric(ncol(Z)))
    S <- score(final)
    O <- score(matched)
    z <- sm %>% dplyr::mutate(MITRA = rowMeans(S[, mitra_paths, drop = FALSE]),
                              ER_proteostasis = S[, er_path],
                              MITRA_original = rowMeans(O[, mitra_paths, drop = FALSE]),
                              ER_original = O[, er_path], Dataset = accession, Model = model,
                              Overlap_removed = REMOVE_SCORE_OVERLAP)
    for (k in paths) z[[k]] <- S[, k]
    means <- z %>% dplyr::group_by(Group) %>%
      dplyr::summarise(N = dplyr::n(), MITRA = mean(MITRA),
                       ER_proteostasis = mean(ER_proteostasis), .groups = "drop")
    rho <- function(x, y) if (length(x) > 1L && stats::sd(x) > 0 && stats::sd(y) > 0) {
      stats::cor(x, y, method = "spearman")
    } else NA_real_
    correlation <- tibble::tibble(N = nrow(z), Rho = rho(z$MITRA, z$ER_proteostasis),
                                  Rho_original = rho(z$MITRA_original, z$ER_original))
    wr(z, "Fig4D_ALL_sample_scores")
    wr(means, "Fig4D_group_centroids")
    wr(correlation, "Fig4D_descriptive_correlation")

    # 8. Publication styling consistent with original v3.
    style <- base_theme + ggplot2::theme(
      plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#B5B5B5", linewidth = .7),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 10, face = "bold", colour = "#20252A"),
      axis.text = ggplot2::element_text(size = 10, colour = "#20252A"),
      axis.title = ggplot2::element_text(size = 11, face = "plain"),
      legend.position = "bottom", legend.direction = "horizontal", legend.box = "horizontal",
      legend.title = ggplot2::element_blank(), legend.text = ggplot2::element_text(size = 9),
      legend.key = ggplot2::element_blank(),
      plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.08,
                                           margin = ggplot2::margin(t = 6)),
      plot.caption.position = "plot", plot.margin = ggplot2::margin(7, 10, 8, 8))
    caption <- paste0("Points: individual tumors; rings: group means. Within-model gene-z VST; equal-weight four MITRA sets. ",
                      if (REMOVE_SCORE_OVERLAP) "Shared ER genes excluded from MITRA. " else "Shared genes retained. ",
                      "Zero denotes the standardized origin, not vehicle mean. Descriptive, not independent validation.")
    p <- ggplot2::ggplot(z, ggplot2::aes(MITRA, ER_proteostasis, colour = Group, shape = Group)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#B4B4B4", linewidth = .5) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#B4B4B4", linewidth = .5) +
      ggplot2::geom_point(size = POINT_SIZE, alpha = .90) +
      ggplot2::geom_point(data = means, size = CENTROID_SIZE, alpha = 1, show.legend = FALSE) +
      ggplot2::geom_point(data = means, shape = 1, colour = "#20252A", size = CENTROID_SIZE + 1.2,
                          stroke = .65, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = group_colors, breaks = group_order) +
      ggplot2::scale_shape_manual(values = group_shapes, breaks = group_order) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = .14)) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = .14)) + style +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1), shape = ggplot2::guide_legend(nrow = 1)) +
      ggplot2::labs(x = "MITRA expression score", y = "ER proteostasis score", colour = NULL, shape = NULL,
                    caption = stringr::str_wrap(caption, width = max(50, floor(W * 13))))
    if (LABEL_SAMPLES) {
      if (!requireNamespace("ggrepel", quietly = TRUE)) stop("Install ggrepel for sample labels.")
      p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = Sample_id), size = 2.5, seed = 42, show.legend = FALSE)
    }
    export(p, ID, z, W, H)
    preview_plot(p)
    # 9. Optional supplementary group-wise view of the same scores.
    pp <- NULL
    if (MAKE_SUPPLEMENT) {
      zl <- z %>% dplyr::select(Sample_id, Group, MITRA, ER_proteostasis) %>%
        tidyr::pivot_longer(c(MITRA, ER_proteostasis), names_to = "Program", values_to = "Score") %>%
        dplyr::mutate(Program = factor(Program, levels = c("MITRA", "ER_proteostasis"),
                                       labels = c("MITRA", "ER proteostasis")))
      pp <- ggplot2::ggplot(zl, ggplot2::aes(Group, Score, colour = Group)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#B4B4B4", linewidth = .5) +
        ggplot2::geom_point(position = ggplot2::position_jitter(width = .09, height = 0, seed = 42), size = 3) +
        ggplot2::stat_summary(fun = mean, geom = "crossbar", width = .55, colour = "#20252A", linewidth = .5) +
        ggplot2::facet_wrap(~Program, nrow = 1) +
        ggplot2::scale_colour_manual(values = group_colors) + style +
        ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 11)) +
        ggplot2::labs(x = NULL, y = "Expression score", caption = "Individual tumors; horizontal bars indicate means. Same scores as Fig. 4D.")
      export(pp, "FigS4_program_scores_by_group", zl, 7.5, 3.8)
    }
    message("Completed Figure 4D; outputs in ", out)
    invisible(list(plot = p, data = z, scores = z, centroids = means,
                   coverage = coverage, gene_audit = audit, correlation = correlation,
                   supplementary_plot = pp))
  }

  # Run automatically when sourced. Errors are not silently swallowed.
  fig4D <- run_fig4D()

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
