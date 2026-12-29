# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig3D"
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
  # FIGURE 3D | Time-resolved MITRA transcriptional remodeling
  # Design: Fig2A_publication_v2.R; scoring: Fig3C_publication.R
  # Shared dependencies are loaded automatically by the panel entry point.
  # ============================================================

  run_fig3D <- function(MIN_SCORE_GENES = 3L,
                        PREFERRED_SCORE_GENES = 10L,
                        ALLOW_PARTIAL_MODELS = TRUE,
                        SHOW_SE = FALSE,
                        LAYOUT = c("single_row", "module_rows"),
                        W = 11, H = NULL) {
    LAYOUT <- match.arg(LAYOUT)
    if (is.null(H)) H <- if (LAYOUT == "single_row") 3.8 else 7.0
    stopifnot(MIN_SCORE_GENES >= 1, PREFERRED_SCORE_GENES >= MIN_SCORE_GENES,
              W > 0, H > 0)
    for (nm in c("canon", "get_gmt")) {
      if (!exists(nm, mode = "function", inherits = TRUE))
        stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    for (nm in c("meta", "de_dir", "out", "base_theme")) {
      if (!exists(nm, inherits = TRUE))
        stop("Source 00-figure-helpers.R first: missing ", nm)
    }
    prefix <- if (LAYOUT == "single_row") "Fig3D_MITRA_timecourse" else
      "Fig3D_MITRA_timecourse_module_rows"
    write_out <- function(x, suffix) {
      readr::write_csv(x, file.path(out, paste0(prefix, "_", suffix, ".csv")))
    }

    # ----------------------------------------------------------
    # 1. Formatting: match the uploaded Figure 2A template
    # ----------------------------------------------------------
    drug_colors <- c("BI inhibitor" = "#315A94", "Poziotinib" = "#CB9867")
    model_order <- c("NCI-H2170-YVMA", "NCI-H1781", "AU565", "OE19", "CTG-2534")
    module_order <- c("Mitochondrial translation", "Cytosolic translation",
                      "Mitochondrial protein import")
    module_linetypes <- stats::setNames(c("solid", "longdash", "dotted"), module_order)
    module_shapes <- stats::setNames(c(16, 17, 15), module_order)
    LINE_WIDTH <- 1.0
    POINT_SIZE <- 2.7
    AXIS_FONT <- 10
    TITLE_FONT <- 12
    STRIP_FONT <- 11
    LEGEND_FONT <- 9
    PANEL_SPACING <- 0.45

    # ----------------------------------------------------------
    # 2. Full curated signatures, identical to Fig3A modules
    # ----------------------------------------------------------
    # Retain Fig3C's two translation signatures unchanged:
    # remove their mutual overlap from both. Then remove genes
    # in either retained translation signature from the import
    # signature ONLY. All three final scoring sets are disjoint.
    # Each gene contributes once, not once per component pathway.
    pathway_spec <- tibble::tribble(
      ~Pathway, ~Biology,
      "OXPHOS: MT-Ribosome Subunits: Small", module_order[1],
      "OXPHOS: MT-Ribosome Subunits: Large", module_order[1],
      "OXPHOS: MT-Ribosome: Biogenesis/Assembly", module_order[1],
      "Cyto-Ribosome: Subunits: 40S", module_order[2],
      "Cyto-Ribosome: Subunits: 60S", module_order[2],
      "Cyto-Ribosome: Biogenesis: 40S", module_order[2],
      "Cyto-Ribosome: Biogenesis: 60S", module_order[2],
      "Cytosolic Protein Import: Tomm", module_order[3],
      "Cytosolic Protein Import: Timm", module_order[3],
      "Cytosolic Protein Import: Pre-sequence Cleavage", module_order[3],
      "Cytosolic Protein Import: Thioprotein Import", module_order[3]
    ) %>% dplyr::mutate(Key = canon(Pathway))
    stopifnot(!anyDuplicated(pathway_spec$Key))
    gs <- get_gmt("Human")
    missing_sets <- setdiff(pathway_spec$Key, names(gs))
    if (length(missing_sets)) stop("Missing GMT pathways: ", paste(missing_sets, collapse = "; "))
    pathway_membership <- purrr::map_dfr(seq_len(nrow(pathway_spec)), function(i) {
      g <- unique(toupper(trimws(gs[[pathway_spec$Key[i]]])))
      g <- g[!is.na(g) & nzchar(g)]
      if (!length(g)) stop("Empty GMT pathway: ", pathway_spec$Pathway[i])
      tibble::tibble(Pathway = pathway_spec$Pathway[i], Biology = pathway_spec$Biology[i], Gene = g)
    }) %>% dplyr::distinct()
    signatures <- lapply(split(pathway_membership$Gene, pathway_membership$Biology),
                         function(g) sort(unique(g)))
    signatures <- signatures[module_order]
    write_out(pathway_membership, "complete_GMT_pathway_membership")

    # ----------------------------------------------------------
    # 3. Human experimental design (same inventory as Fig2A/3C)
    # ----------------------------------------------------------
    eligible <- meta %>% dplyr::filter(Species == "Human",
                                      grepl("^Treatment_vs_control", Contrast_type))
    design <- eligible %>% dplyr::distinct(Dataset, Model, Species)
    normalize_model <- function(x) stringr::str_replace_all(x, "[\u2013\u2212]", "-")
    if (!nrow(design)) stop("No human treatment-versus-control comparisons")
    if (anyDuplicated(normalize_model(design$Model))) stop("Multiple datasets or names per model")
    if (!setequal(normalize_model(design$Model), model_order))
      stop("Unexpected model inventory: ", paste(design$Model, collapse = ", "))
    write_out(eligible, "comparison_inventory")

    # ----------------------------------------------------------
    # 4. Reproduce Fig3C sample-level scoring; add protein import
    # ----------------------------------------------------------
    score_model <- function(accession, model, sp) {
      message("Scoring ", accession, " | ", model)
      stem <- gsub("[^A-Za-z0-9_.-]+", "_", paste(accession, model, sep = "_"))
      rds <- file.path(de_dir, paste0(stem, "_DESeq2.rds"))
      map <- file.path(de_dir, paste0(accession, "_gene_mapping.csv"))
      if (!file.exists(rds)) stop("Missing DESeq2 object: ", rds)
      if (!file.exists(map)) stop("Missing gene mapping: ", map)
      obj <- readRDS(rds)
      mp <- readr::read_csv(map, show_col_types = FALSE)
      stopifnot(all(c("GeneID", "Gene") %in% names(mp)))
      mp <- mp %>% dplyr::transmute(GeneID = as.character(GeneID), Gene = trimws(as.character(Gene))) %>%
        dplyr::filter(!is.na(GeneID), nzchar(GeneID), !is.na(Gene), nzchar(Gene)) %>% dplyr::distinct()
      ambiguous <- mp %>% dplyr::count(GeneID) %>% dplyr::filter(n > 1) %>% dplyr::pull(GeneID)
      if (length(ambiguous)) warning(model, ": excluding ", length(ambiguous), " ambiguous gene IDs")
      mp <- mp %>% dplyr::filter(!GeneID %in% ambiguous)
      V <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(obj, blind = FALSE))
      ids <- tibble::tibble(GeneID = rownames(V), Mean = rowMeans(V)) %>%
        dplyr::left_join(mp, by = "GeneID") %>% dplyr::filter(!is.na(Gene), nzchar(Gene)) %>%
        dplyr::mutate(Gene_key = toupper(trimws(Gene))) %>%
        dplyr::arrange(dplyr::desc(Mean), GeneID) %>% dplyr::distinct(Gene_key, .keep_all = TRUE)
      if (!nrow(ids)) stop("No mapped gene symbols")
      V <- V[ids$GeneID, , drop = FALSE]
      rownames(V) <- ids$Gene_key

      # Retain the same treatment/control samples as Fig3C.
      mm <- eligible %>% dplyr::filter(Dataset == accession, Model == model, Species == sp)
      controls <- unique(mm$Denominator)
      tr <- mm %>% dplyr::distinct(Numerator, Drug)
      if (anyDuplicated(tr$Numerator)) stop("Conflicting drug assignments")
      if (length(intersect(controls, tr$Numerator))) stop("Group is both a treatment and a control")
      cd <- as.data.frame(SummarizedExperiment::colData(obj))
      if (!"Group" %in% names(cd) || !all(colnames(V) %in% rownames(cd))) stop("Invalid sample metadata")
      sm <- tibble::tibble(Sample_id = colnames(V), Group = as.character(cd[colnames(V), "Group"])) %>%
        dplyr::left_join(tr, by = c("Group" = "Numerator")) %>%
        dplyr::mutate(Treatment = dplyr::case_when(
          Group %in% controls ~ "Control",
          Drug %in% c("BI-1622", "BI-4142") ~ "BI inhibitor",
          Drug == "Poziotinib" ~ "Poziotinib", TRUE ~ NA_character_))
      if (anyNA(sm$Treatment)) warning(model, ": excluding ", sum(is.na(sm$Treatment)), " unrecognized samples")
      sm <- sm %>% dplyr::filter(!is.na(Treatment))
      if (nrow(sm) < 3 || !any(sm$Treatment == "Control") || !any(sm$Treatment != "Control"))
        stop("Insufficient eligible control or treatment samples")
      # Audit groups with no samples, rather than inventing observations.
      absent <- setdiff(unique(c(controls, tr$Numerator)), sm$Group)
      if (length(absent)) warning(model, ": metadata groups without eligible samples: ", paste(absent, collapse = "; "))
      V <- V[, sm$Sample_id, drop = FALSE]
      s <- apply(V, 1, stats::sd)
      V <- V[is.finite(s) & s > 0, , drop = FALSE]
      if (!nrow(V)) stop("No variable genes")
      Vz <- t(scale(t(V)))
      Vz <- Vz[apply(Vz, 1, function(x) all(is.finite(x))), , drop = FALSE]

      # Pairwise disjoint signatures; preserve Fig3C default MT/CT scores.
      matched <- lapply(signatures, intersect, y = rownames(Vz))
      shared_mt_ct <- intersect(matched[[1]], matched[[2]])
      final <- matched
      final[[1]] <- setdiff(matched[[1]], shared_mt_ct)
      final[[2]] <- setdiff(matched[[2]], shared_mt_ct)
      final[[3]] <- setdiff(matched[[3]], union(final[[1]], final[[2]]))
      stopifnot(length(unlist(final)) == length(unique(unlist(final))))
      gene_audit <- purrr::map_dfr(module_order, function(m) {
        g <- signatures[[m]]
        tibble::tibble(Biology = m, Gene = g, Mapped = g %in% ids$Gene_key,
                       Variable = g %in% matched[[m]], Included = g %in% final[[m]])
      }) %>% dplyr::mutate(Dataset = accession, Model = model, Species = sp)
      coverage <- gene_audit %>% dplyr::group_by(Dataset, Model, Species, Biology) %>%
        dplyr::summarise(GMT_genes = dplyr::n(), Mapped_genes = sum(Mapped),
                         Variable_genes = sum(Variable), Final_genes = sum(Included), .groups = "drop") %>%
        dplyr::mutate(Final_fraction = Final_genes/GMT_genes,
                      Genes_lost_overlap = Variable_genes - Final_genes,
                      Status = dplyr::case_when(Final_genes < MIN_SCORE_GENES ~ "Insufficient",
                        Final_genes < PREFERRED_SCORE_GENES ~ "Low gene count", TRUE ~ "Adequate gene count"))
      component_coverage <- pathway_membership %>%
        dplyr::left_join(dplyr::select(gene_audit, Biology, Gene, Mapped, Variable, Included),
                         by = c("Biology", "Gene")) %>%
        dplyr::group_by(Biology, Pathway) %>%
        dplyr::summarise(GMT_genes = dplyr::n(), Mapped_genes = sum(Mapped),
                         Variable_genes = sum(Variable), Final_genes = sum(Included), .groups = "drop") %>%
        dplyr::mutate(Dataset = accession, Model = model, Species = sp)
      print(coverage, n = Inf, width = Inf)
      # No automatic relaxation or substitution of pathways.
      # Keep eligible modules even if another module lacks sufficient genes.
      valid <- coverage$Biology[coverage$Final_genes >= MIN_SCORE_GENES]
      if (any(coverage$Status != "Adequate gene count")) warning(model, ": low or insufficient signature coverage; inspect audit")
      if (any(component_coverage$Final_genes == 0)) warning(model, ": at least one component has zero eligible genes")

      # Treatment times come from the existing metadata, not inferred.
      # A sample is counted once even when its group contributes multiple contrasts.
      tm <- mm %>% dplyr::distinct(Numerator, Time)
      if (anyDuplicated(tm$Numerator)) stop("Conflicting treatment times")
      sm <- sm %>% dplyr::left_join(tm, by = c("Group" = "Numerator")) %>%
        dplyr::mutate(Dataset = accession, Model = model, Species = sp)
      if (any(sm$Treatment != "Control" & !is.finite(sm$Time)))
        warning(model, ": treatment samples without finite time will not be plotted")
      scores <- purrr::map_dfr(valid, function(m) {
        raw_score <- colMeans(Vz[final[[m]], sm$Sample_id, drop = FALSE])
        ctrl_mean <- mean(raw_score[sm$Treatment == "Control"])
        sm %>% dplyr::mutate(Biology = m, Score = unname(raw_score),
          Centered_score = Score - ctrl_mean, N_genes = length(final[[m]]),
          N_control = sum(Treatment == "Control"), Control_mean = ctrl_mean)
      })
      if (nrow(scores)) stopifnot(all(is.finite(scores$Centered_score)))
      list(scores = scores, coverage = coverage, component_coverage = component_coverage,
           gene_audit = gene_audit, status = if (length(valid) == 3) "Success" else if (length(valid)) "Partial" else "Skipped",
           reason = if (length(valid) == 3) NA_character_ else paste("Insufficient:", paste(setdiff(module_order, valid), collapse = "; ")),
           Dataset = accession, Model = model)
    }
    safe_model <- function(accession, model, sp) {
      tryCatch(score_model(accession, model, sp), error = function(e) {
        warning(model, ": ", conditionMessage(e))
        list(scores = NULL, coverage = NULL, component_coverage = NULL, gene_audit = NULL,
             status = "Failed", reason = conditionMessage(e), Dataset = accession, Model = model)
      })
    }
    res <- purrr::pmap(list(design$Dataset, design$Model, design$Species), safe_model)
    status <- purrr::map_dfr(res, function(x) tibble::tibble(Dataset = x$Dataset, Model = x$Model,
                                          Status = x$status, Reason = x$reason))
    coverage <- purrr::map_dfr(res, "coverage")
    component_coverage <- purrr::map_dfr(res, "component_coverage")
    audit <- purrr::map_dfr(res, "gene_audit")
    scores <- purrr::map_dfr(res, "scores")
    write_out(status, "model_processing_status")
    if (nrow(coverage)) write_out(coverage, "ALL_module_coverage")
    if (nrow(component_coverage)) write_out(component_coverage, "ALL_component_coverage")
    if (nrow(audit)) write_out(audit, "ALL_gene_audit")
    print(status, n = Inf, width = Inf)
    if (!nrow(scores)) stop("No eligible sample scores; inspect coverage and status exports")
    if (!ALLOW_PARTIAL_MODELS && any(status$Status != "Success")) stop("Incomplete model coverage; inspect audits")
    scores <- scores %>% dplyr::mutate(Model = factor(normalize_model(Model), levels = model_order),
                                        Biology = factor(Biology, levels = module_order))
    stopifnot(!anyNA(scores$Model), !anyDuplicated(scores[c("Dataset", "Model", "Sample_id", "Biology")]))
    write_out(scores, "ALL_sample_scores")
    missing_time <- scores %>% dplyr::filter(Treatment != "Control", !is.finite(Time)) %>%
      dplyr::distinct(Dataset, Model, Group, Sample_id)
    write_out(missing_time, "treated_samples_without_time")
    membership <- audit %>% dplyr::filter(Included) %>% dplyr::select(Dataset, Model, Species, Biology, Gene)
    write_out(membership, "scoring_gene_membership")

    # ----------------------------------------------------------
    # 5. Aggregate independent biological samples by actual group
    # ----------------------------------------------------------
    # Control means are reference only, not artificial t = 0 dots.
    # Do not pool multiple doses or groups at a common drug/time.
    z <- scores %>% dplyr::filter(Treatment != "Control", is.finite(Time)) %>%
      dplyr::mutate(Drug_class = factor(Treatment, levels = names(drug_colors))) %>%
      dplyr::group_by(Dataset, Model, Drug, Drug_class, Group, Time, Biology) %>%
      dplyr::summarise(N = dplyr::n(), Mean_score = mean(Centered_score),
        SD = stats::sd(Centered_score), SE = SD / sqrt(N), N_genes = dplyr::first(N_genes),
        N_control = dplyr::first(N_control), .groups = "drop") %>%
      dplyr::arrange(Model, Biology, Drug, Time)
    if (!nrow(z)) stop("No treated samples with finite experimental time")
    if (anyDuplicated(z[c("Model", "Drug", "Time", "Biology")]))
      stop("Multiple treatment groups per model/drug/time/module. Separate dose trajectories explicitly.")
    # Annotate exact control comparisons in separate table (pooled reference in plot).
    # Keep sample and group statistics distinct from enrichment statistics.
    write_out(z, "treatment_group_scores")
    # Optional cross-panel consistency audit; no effect on the primary figure.
    # Read the original exported Fig3C scores rather than requiring shared R state.
    prior_file <- file.path(dirname(panel_dir), "Fig3C", "results", "Fig3C_ALL_sample_scores.csv")
    if (file.exists(prior_file)) {
      prior <- list(scores = readr::read_csv(prior_file, show_col_types = FALSE,
        col_types = readr::cols(Sample_id = readr::col_character(), .default = readr::col_guess())))
      if (is.list(prior) && is.data.frame(prior$scores) &&
          all(c("Dataset", "Model", "Sample_id", "MT_TRANSLATION_centered", "CYTO_TRANSLATION_centered") %in% names(prior$scores))) {
        prior_long <- prior$scores %>%
          dplyr::transmute(Dataset, Model = as.character(Model), Sample_id,
            `Mitochondrial translation` = MT_TRANSLATION_centered,
            `Cytosolic translation` = CYTO_TRANSLATION_centered) %>%
          tidyr::pivot_longer(cols = dplyr::all_of(module_order[1:2]), names_to = "Biology", values_to = "Fig3C_score")
        chk <- scores %>% dplyr::filter(Biology %in% module_order[1:2]) %>%
          dplyr::transmute(Dataset, Model = as.character(Model), Sample_id, Biology = as.character(Biology),
                           Fig3D_score = Centered_score) %>%
          dplyr::full_join(prior_long, by = c("Dataset", "Model", "Sample_id", "Biology")) %>%
          dplyr::mutate(Difference = Fig3D_score - Fig3C_score)
        write_out(chk, "Fig3C_score_consistency")
        if (any(!is.finite(chk$Difference) | abs(chk$Difference) > 1e-8))
          warning("Fig3C scores differ or samples are absent; check coverage and prior overlap settings")
      }
    }

    # ----------------------------------------------------------
    # 6. Horizontal publication layout (Figure 2A template)
    # ----------------------------------------------------------
    # Use actual observed treatment-time ticks, not hard-coded ticks.
    # Match the facet limits to each model's observed time range.
    # ggplot2 may pass expanded limits to the breaks function.
    # If two models share the same range but differ in interior times,
    # use the union of those observed times (points still show actual times).
    time_sets <- lapply(split(z$Time, z$Model, drop = TRUE), function(x) sort(unique(x)))
    time_breaks <- function(limits) {
      if (length(limits) != 2 || any(!is.finite(limits))) return(numeric(0))
      tol <- 1e-7 * max(1, abs(limits))
      hits <- vapply(time_sets, function(t) {
        rr <- range(t)
        expanded <- rr + c(-1, 1) * 0.10 * diff(rr)
        all(abs(rr - limits) < tol) || all(abs(expanded - limits) < tol)
      }, logical(1))
      candidates <- if (any(hits)) unlist(time_sets[hits], use.names = FALSE) else
        unlist(time_sets, use.names = FALSE)
      sort(unique(candidates[candidates >= limits[1] - tol & candidates <= limits[2] + tol]))
    }
    caption <- paste0("Points: biological-sample means of gene-wise standardized VST scores, centered on pooled available controls within model. ",
      "Lines are descriptive, not paired longitudinal measurements. Nonoverlapping signatures; import excludes retained translation genes.",
      if (SHOW_SE) " Error bars: SEM of treated samples; control-reference uncertainty not included." else "")
    missing <- coverage %>% dplyr::filter(Final_genes < MIN_SCORE_GENES)
    if (nrow(missing)) caption <- paste0(caption, " Insufficient module coverage: ",
       paste(paste(missing$Model, missing$Biology, sep = "/"), collapse = "; "), ".")
    if (any(status$Status == "Failed")) caption <- paste0(caption, " Failed models: ",
       paste(status$Model[status$Status == "Failed"], collapse = ", "), ".")
    if (nrow(missing_time)) caption <- paste0(caption, " ", nrow(missing_time),
      " treated samples lack a finite time and are not plotted.")
    # The layer used for lines has >= 2 distinct observed times.
    line_data <- z %>% dplyr::group_by(Model, Drug, Biology) %>%
      dplyr::filter(dplyr::n_distinct(Time) >= 2) %>% dplyr::ungroup()
    p <- ggplot2::ggplot(z, ggplot2::aes(Time, Mean_score, colour = Drug_class,
                              linetype = Biology, shape = Biology,
                              group = interaction(Drug, Biology))) +
      ggplot2::geom_hline(yintercept = 0, colour = "#B4B4B4", linetype = "dashed", linewidth = 0.65) +
      ggplot2::geom_line(data = line_data, linewidth = LINE_WIDTH, lineend = "round") +
      {if (SHOW_SE) ggplot2::geom_errorbar(data = dplyr::filter(z, is.finite(SE)),
        ggplot2::aes(ymin = Mean_score - SE, ymax = Mean_score + SE), width = 0, linewidth = 0.4, show.legend = FALSE)} +
      ggplot2::geom_point(size = POINT_SIZE) +
      {if (LAYOUT == "single_row") ggplot2::facet_wrap(~Model, ncol = 5, nrow = 1, scales = "free_x", drop = FALSE)
       else ggplot2::facet_grid(Biology ~ Model, scales = "free_x", drop = FALSE)} +
      ggplot2::scale_colour_manual(values = drug_colors, breaks = names(drug_colors), name = NULL) +
      ggplot2::scale_linetype_manual(values = module_linetypes, breaks = module_order, name = "Program") +
      ggplot2::scale_shape_manual(values = module_shapes, breaks = module_order, name = "Program") +
      ggplot2::scale_x_continuous(breaks = time_breaks,
        labels = function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE),
        expand = ggplot2::expansion(mult = c(0.10, 0.10))) +
      ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
        expand = ggplot2::expansion(mult = c(0.10, 0.12))) +
      ggplot2::guides(colour = ggplot2::guide_legend(order = 1, nrow = 1,
        override.aes = list(linetype = "solid", shape = 16, linewidth = LINE_WIDTH, size = POINT_SIZE)),
        linetype = ggplot2::guide_legend(order = 2, nrow = 1, override.aes = list(colour = "#303030")),
        shape = ggplot2::guide_legend(order = 2, nrow = 1)) +
      base_theme + ggplot2::theme(
        plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(colour = "#B5B5B5", fill = NA, linewidth = 0.8),
        strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = STRIP_FONT, face = "plain", colour = "black", margin = ggplot2::margin(b = 8)),
        axis.text.x = ggplot2::element_text(size = AXIS_FONT, colour = "#303030", angle = 0, hjust = 0.5),
        axis.text.y = ggplot2::element_text(size = AXIS_FONT, colour = "#303030"),
        axis.title.x = ggplot2::element_text(size = TITLE_FONT, face = "plain", margin = ggplot2::margin(t = 8)),
        axis.title.y = ggplot2::element_text(size = TITLE_FONT, face = "plain", margin = ggplot2::margin(r = 8)),
        axis.ticks = ggplot2::element_line(colour = "#555555", linewidth = 0.4),
        axis.ticks.length = grid::unit(1.5, "mm"),
        panel.spacing.x = grid::unit(PANEL_SPACING, "cm"),
        panel.spacing.y = grid::unit(0.35, "cm"),
        legend.position = "bottom", legend.justification = "center", legend.direction = "horizontal", legend.box = "vertical",
        legend.title = ggplot2::element_blank(), legend.text = ggplot2::element_text(size = LEGEND_FONT, colour = "black"),
        legend.background = ggplot2::element_blank(), legend.key = ggplot2::element_blank(),
        legend.key.width = grid::unit(0.8, "cm"), legend.key.height = grid::unit(0.35, "cm"),
        legend.spacing.y = grid::unit(0, "cm"), legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.caption = ggplot2::element_text(size = 8, colour = "#444444", hjust = 0, lineheight = 1.1, margin = ggplot2::margin(t = 6)),
        plot.caption.position = "plot", plot.margin = ggplot2::margin(8, 12, 8, 10)) +
      ggplot2::labs(title = NULL, subtitle = NULL, x = "Treatment time (h)",
        y = expression(Delta ~ "Expression score"), caption = stringr::str_wrap(caption, width = floor(W*12)))
    # Preserve the original base PDF device (no Cairo dependency).
    save_pdf(file.path(plot_dir, paste0(prefix, ".pdf")), p, device = "pdf", width = W, height = H, units = "in", bg = "white")
    write_out(z, "data")
    preview_plot(p)
    invisible(list(plot = p, scores = scores, group_summary = z, coverage = coverage,
                   component_coverage = component_coverage, membership = membership, status = status))
  }

  # Primary, horizontal single-row figure.
  fig3D <- run_fig3D(LAYOUT = "single_row",
                     #SHOW_SE = TRUE,
                     W = 10,
                     H = 3.5
  )
  # fig3D <- run_fig3D(LAYOUT = "module_rows",
  #                    SHOW_SE = TRUE,
  #                    W = 11,
  #                    H = 6
  #                    )
  # Optional cleaner 3 x 5 layout with separate rows for each module:
  # fig3D_rows <- run_fig3D(LAYOUT = "module_rows")

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
