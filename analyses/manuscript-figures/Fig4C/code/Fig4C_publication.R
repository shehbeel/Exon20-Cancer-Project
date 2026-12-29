# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig4C"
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
  # FIGURE 4C | ER proteostasis gene remodeling in acquired resistance
  # Standalone panel; adapted from Fig4_publication_v3.R (analysis)
  # and Fig2D_publication_v2.R (gene-level heatmap and formatting).
  # Shared dependencies are loaded automatically by the panel entry point.
  # No DESeq2 or fgsea recalculation. Original Wald statistics only.
  # ============================================================

  run_fig4C <- function(
      GENE_FDR = 0.05,
      FDR_METHOD = "BY",
      ER_EMPTY_FALLBACK = c("all", "leading_edge", "none"),
      MOUSE_GMT = NULL,
      W = 6.5, H = NULL,
      BLOCK_GAP = 0.30, MODULE_GAP = 0.18,
      MODULE_WIDTH = 2.5, GENE_WIDTH = 2.0, LABEL_GAP = 0.10,
      MODULE_FONT = 2.9, GENE_FONT = 2.7,
      MODEL_FONT = 3, SPECIES_FONT = 3.5,
      X_FONT = 7.7, LEGEND_FONT = 8, CAPTION_FONT = 8,
      MAX_WALD_BREAKS = 5L,
      SHOW_LE_MARKS = TRUE
  ) {
    # ==========================================================
    # 1. PARAMETERS AND DEPENDENCIES
    # ==========================================================
    ER_EMPTY_FALLBACK <- match.arg(ER_EMPTY_FALLBACK)
    stopifnot(length(GENE_FDR) == 1L, is.finite(GENE_FDR),
              GENE_FDR > 0, GENE_FDR < 1,
              FDR_METHOD %in% c("BY", "BH"),
              W > 0, is.null(H) || H > 0,
              BLOCK_GAP >= 0, MODULE_GAP >= 0,
              MODULE_WIDTH > 0, GENE_WIDTH > 0, LABEL_GAP >= 0,
              MAX_WALD_BREAKS >= 3, MAX_WALD_BREAKS == floor(MAX_WALD_BREAKS))
    for (nm in c("canon", "read_rank")) {
      if (!exists(nm, mode = "function", inherits = TRUE)) {
        stop("Source 00-figure-helpers.R first: missing ", nm)
      }
    }
    for (nm in c("meta", "d", "out", "FDR", "base_theme", "teal", "purple", "species_colors")) {
      if (!exists(nm, inherits = TRUE)) {
        stop("Source 00-figure-helpers.R first: missing ", nm)
      }
    }
    # Local pipe; all data verbs explicitly namespaced to avoid masking.
    `%>%` <- magrittr::`%>%`
    PATHWAY_FDR <- FDR
    MISSING_COLOR <- "#E5E5E5"
    wr <- function(dat, suffix) {
      readr::write_csv(dat, file.path(out, paste0("Fig4C_", suffix, ".csv")))
    }

    # ==========================================================
    # 2. PRESPECIFIED MOUSE ER GENE SETS
    # ==========================================================
    # Same curated ER pathways as Fig4B and original Fig4C.
    # Use the complete GMT universe, not significant leading edges.
    er_spec <- tibble::tribble(
      ~Pathway, ~Component, ~Component_order,
      "UPR MT/ER: Sensor/Initiator: UPR ER", "ER UPR sensors", 1L,
      "UPR MT/ER: Target-Gene: UPR ER", "ER UPR targets", 2L
    ) %>% dplyr::mutate(Key = canon(Pathway))
    stopifnot(!anyDuplicated(er_spec$Key))
    wr(er_spec, "ER_pathway_specification")

    # Preserve original Figure 4 curated mouse GMT selection.
    if (is.null(MOUSE_GMT)) {
      if (!exists("root_dir", inherits = TRUE)) stop("Set MOUSE_GMT explicitly or source helpers defining root_dir.")
      gene_dirs <- c(file.path(root_dir, "data", "genesets"), file.path(root_dir, "genesets"))
      candidates <- unlist(lapply(gene_dirs, function(x) file.path(x, c(
        "24_11.27_MT-SpaceBio_Pathways_Ms_Recent(1).gmt",
        "24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt"
      ))), use.names = FALSE)
      available <- candidates[file.exists(candidates)]
      if (!length(available)) stop("Curated mouse GMT not found; provide MOUSE_GMT explicitly.")
      MOUSE_GMT <- available[1]
    }
    if (!file.exists(MOUSE_GMT)) stop("GMT not found: ", MOUSE_GMT)
    fields <- strsplit(readLines(MOUSE_GMT, warn = FALSE), "\t", fixed = TRUE)
    fields <- Filter(function(x) length(x) >= 2L && nzchar(trimws(x[1])), fields)
    if (!length(fields)) stop("No valid GMT rows: ", MOUSE_GMT)
    keys <- canon(vapply(fields, function(x) trimws(x[1]), character(1)))
    if (anyDuplicated(keys)) stop("Duplicate canonical pathway names in mouse GMT.")
    gmt <- stats::setNames(lapply(fields, function(x) {
      g <- trimws(x[-c(1, 2)])
      unique(g[!is.na(g) & nzchar(g)])
    }), keys)
    missing_sets <- setdiff(er_spec$Key, names(gmt))
    if (length(missing_sets)) stop("Missing ER GMT pathways: ", paste(missing_sets, collapse = "; "))
    wr(tibble::tibble(Mouse_GMT = normalizePath(MOUSE_GMT),
                      GMT_MD5 = unname(tools::md5sum(MOUSE_GMT))), "GMT_input")

    membership <- purrr::map_dfr(seq_len(nrow(er_spec)), function(i) {
      sym <- gmt[[er_spec$Key[i]]]
      if (!length(sym)) stop("Empty ER GMT set: ", er_spec$Pathway[i])
      tibble::tibble(Gene = toupper(sym), GMT_symbol = sym,
                     Key = er_spec$Key[i], Pathway = er_spec$Pathway[i],
                     Component = er_spec$Component[i],
                     Component_order = er_spec$Component_order[i])
    }) %>% dplyr::distinct(Gene, Key, .keep_all = TRUE)
    universe <- sort(unique(membership$Gene))
    stopifnot(length(universe) > 0L)
    wr(membership, "ER_GMT_membership")
    wr(membership %>% dplyr::count(Component, Component_order, name = "Total_Genes"),
       "ER_gene_set_sizes")

    # ==========================================================
    # 3. EXPERIMENTAL MODEL AND SEVEN PLANNED MOUSE CONTRASTS
    # ==========================================================
    # Only Resistance vs TAK determines gene selection.
    # All other columns are descriptive, not independent replication.
    rmeta <- meta %>% dplyr::filter(Species == "Mouse", Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L || anyNA(rmeta$Comparison)) stop("Expected exactly one valid mouse Resistance vs TAK comparison.")
    rcomp <- as.character(rmeta$Comparison[[1]])
    accession <- rmeta$Dataset[[1]]
    model <- rmeta$Model[[1]]
    md <- meta %>% dplyr::filter(Species == "Mouse", Dataset == accession, Model == model)
    contrast_meta <- tibble::tribble(
      ~Numerator, ~Denominator, ~Contrast_label, ~Block,
      "TAK", "Vehicle", "TAK / Veh", "Versus vehicle",
      "TDM1", "Vehicle", "TDM1 / Veh", "Versus vehicle",
      "Combo", "Vehicle", "Combo / Veh", "Versus vehicle",
      "Resistance", "Vehicle", "Res / Veh", "Versus vehicle",
      "Combo", "TAK", "Combo / TAK", "Direct contrasts",
      "Combo", "TDM1", "Combo / TDM1", "Direct contrasts",
      "Resistance", "TAK", "Res / TAK", "Direct contrasts"
    ) %>% dplyr::mutate(Ord = dplyr::row_number()) %>%
      dplyr::left_join(md, by = c("Numerator", "Denominator")) %>%
      dplyr::arrange(Ord) %>%
      dplyr::mutate(
        X = Ord + cumsum(dplyr::if_else(Block != dplyr::lag(Block, default = Block[1]), BLOCK_GAP, 0)),
        Contrast_id = dplyr::if_else(is.na(Comparison), paste0("unavailable_", Ord), as.character(Comparison)),
        Selection_contrast = Contrast_id == rcomp
      )
    stopifnot(nrow(contrast_meta) == 7L, !anyDuplicated(contrast_meta$Ord),
              !anyDuplicated(contrast_meta$Contrast_id), sum(contrast_meta$Selection_contrast) == 1L)
    if (anyNA(contrast_meta$Comparison)) warning("Unavailable planned comparisons retained as gray columns.")

    # ==========================================================
    # 4. ORIGINAL DESEQ2 WALD STATISTICS AND COVERAGE
    # ==========================================================
    # Do not reselect duplicate IDs by significance. read_rank() must
    # retain the original symbol-resolution rule used for fgsea.
    rank_results <- lapply(seq_len(nrow(contrast_meta)), function(i) {
      cc <- contrast_meta$Comparison[i]
      empty <- tibble::tibble(Contrast_id = character(), Gene = character(), Wald = numeric())
      if (is.na(cc)) return(list(data = empty, status = "Missing comparison", reason = "Not in meta"))
      cc <- as.character(cc)
      tryCatch({
        rr <- read_rank(cc) %>%
          dplyr::transmute(Contrast_id = cc, Gene = toupper(trimws(as.character(Gene))), Wald = stat) %>%
          dplyr::filter(Gene %in% universe, is.finite(Wald))
        if (anyDuplicated(rr$Gene)) stop("Duplicate ER gene symbols in rank file: ", cc)
        if (!nrow(rr) && cc == rcomp) stop("No finite ER Wald statistics in Resistance vs TAK rank file.")
        list(data = rr, status = if (nrow(rr)) "Read" else "No finite ER genes", reason = NA_character_)
      }, error = function(e) {
        if (cc == rcomp) stop(conditionMessage(e), call. = FALSE)
        warning("Descriptive rank file unavailable: ", cc, ": ", conditionMessage(e))
        list(data = empty, status = "Rank unavailable", reason = conditionMessage(e))
      })
    })
    ranks <- dplyr::bind_rows(lapply(rank_results, `[[`, "data"))
    stopifnot(!anyDuplicated(ranks[c("Contrast_id", "Gene")]), rcomp %in% ranks$Contrast_id)
    contrast_meta$Rank_status <- vapply(rank_results, `[[`, character(1), "status")
    contrast_meta$Rank_reason <- vapply(rank_results, `[[`, character(1), "reason")
    contrast_meta$N_ER_tested <- vapply(rank_results, function(x) nrow(x$data), integer(1))
    wr(contrast_meta, "comparison_labels")
    wr(ranks, "all_ER_Wald_statistics")
    full_grid <- tidyr::expand_grid(Contrast_id = contrast_meta$Contrast_id, Gene = universe) %>%
      dplyr::left_join(ranks, by = c("Contrast_id", "Gene")) %>%
      dplyr::mutate(Tested = is.finite(Wald))
    wr(full_grid, "ER_gene_contrast_coverage")

    # ==========================================================
    # 5. DIRECTIONAL GENE TESTS: SINGLE-MODEL EQUIVALENT OF FIG2D
    # ==========================================================
    # Fig2D: within-model Bonferroni, partial conjunction across models,
    # then correction for testing both directions. Here M = r = 1,
    # one contrast, so these reduce to a two-sided normal Wald test.
    # Missing genes have p=1 and stay in the prespecified FDR family.
    tests <- full_grid %>% dplyr::filter(Contrast_id == rcomp) %>%
      dplyr::mutate(
        P_up = dplyr::if_else(Tested, stats::pnorm(Wald, lower.tail = FALSE), 1),
        P_down = dplyr::if_else(Tested, stats::pnorm(Wald, lower.tail = TRUE), 1),
        P_model_up = P_up, P_model_down = P_down,
        P_PC_up = P_model_up, P_PC_down = P_model_down,
        P = pmin(1, 2 * pmin(P_PC_up, P_PC_down)),
        Preferred_direction = dplyr::case_when(P_PC_up < P_PC_down ~ "Up",
                                               P_PC_down < P_PC_up ~ "Down", TRUE ~ "Tied"),
        Q_BY = stats::p.adjust(P, method = "BY"),
        Q_BH = stats::p.adjust(P, method = "BH"),
        Q_gene = if (FDR_METHOD == "BY") Q_BY else Q_BH,
        Selected_BY = Tested & Q_BY < GENE_FDR,
        Selected_BH = Tested & Q_BH < GENE_FDR,
        Selected = Tested & Q_gene < GENE_FDR
      )
    stopifnot(nrow(tests) == length(universe),
              isTRUE(all.equal(tests$P, ifelse(tests$Tested,
                         2 * stats::pnorm(abs(tests$Wald), lower.tail = FALSE), 1))))
    directional <- tests %>% dplyr::select(Gene, Tested, P_PC_up, P_PC_down) %>%
      tidyr::pivot_longer(c(P_PC_up, P_PC_down), names_to = "Direction", values_to = "P_directional") %>%
      dplyr::mutate(Direction = dplyr::if_else(Direction == "P_PC_up", "Up", "Down"),
                    Q_directional = stats::p.adjust(P_directional, method = FDR_METHOD),
                    Direction_supported = Tested & Q_directional < GENE_FDR)
    wr(directional, "ER_directional_tests")
    tests <- tests %>% dplyr::left_join(
      directional %>% dplyr::select(Gene, Direction, Q_directional, Direction_supported) %>%
        tidyr::pivot_wider(names_from = Direction, values_from = c(Q_directional, Direction_supported)),
      by = "Gene")

    # ==========================================================
    # 6. LEADING-EDGE ANNOTATION (NOT GENE SELECTION)
    # ==========================================================
    # Only existing Resistance vs TAK ER pathway results are used.
    # Restrict leading edge to the exact originating GMT pathway.
    rd <- d %>% dplyr::filter(Species == "Mouse", Dataset == accession,
                              Model == model, Comparison == rcomp, Key %in% er_spec$Key)
    stopifnot(!anyDuplicated(rd[c("Comparison", "Key")]))
    pathway_coverage <- er_spec %>% dplyr::left_join(
      rd %>% dplyr::select(Key, NES, Q), by = "Key") %>%
      dplyr::mutate(Available = is.finite(NES) & is.finite(Q),
                    Significant = Available & Q < PATHWAY_FDR)
    wr(pathway_coverage, "ER_fgsea_coverage")
    le <- rd %>% dplyr::filter(is.finite(NES), is.finite(Q), Q < PATHWAY_FDR) %>%
      dplyr::select(Key, NES, Q, leadingEdge)
    if (is.list(le$leadingEdge)) {
      le$leadingEdge <- vapply(le$leadingEdge, function(x) paste(x, collapse = "; "), character(1))
    }
    le <- le %>% tidyr::separate_rows(leadingEdge, sep = ";\\s*") %>%
      dplyr::mutate(Gene = toupper(trimws(leadingEdge))) %>%
      dplyr::filter(!is.na(Gene), nzchar(Gene), !Gene %in% c("NA", "NULL")) %>%
      dplyr::semi_join(membership, by = c("Key", "Gene")) %>%
      dplyr::distinct(Gene, Key, NES, Q) %>%
      dplyr::left_join(tests %>% dplyr::select(Gene, Wald), by = "Gene") %>%
      dplyr::mutate(Concordant = is.finite(Wald) & is.finite(NES) & NES != 0 & sign(Wald) == sign(NES))
    wr(le, "ER_leading_edges")
    le_summary <- le %>% dplyr::group_by(Gene) %>%
      dplyr::summarise(LE_paths = dplyr::n_distinct(Key),
                       Concordant_LE = any(Concordant, na.rm = TRUE), .groups = "drop")

    # Retain mouse symbol capitalization for display and preserve all
    # gene memberships. Overlapping genes form a separate visual block.
    ml <- membership %>% dplyr::group_by(Gene) %>%
      dplyr::summarise(Symbol = dplyr::first(GMT_symbol),
                       N_components = dplyr::n_distinct(Component),
                       All_components = paste(unique(Component), collapse = "; "),
                       Biology_order = if (dplyr::n_distinct(Component) > 1L) 3L else dplyr::first(Component_order),
                       .groups = "drop") %>%
      dplyr::mutate(Biology = c("ER UPR sensors", "ER UPR targets", "Shared ER programs")[Biology_order],
                    Biology_display = c("ER UPR\nsensors", "ER UPR\ntargets", "Shared ER\nprograms")[Biology_order])
    tests <- tests %>% dplyr::left_join(ml, by = "Gene") %>%
      dplyr::left_join(le_summary, by = "Gene") %>%
      dplyr::mutate(LE_paths = dplyr::coalesce(LE_paths, 0L),
                    Concordant_LE = dplyr::coalesce(Concordant_LE, FALSE))
    wr(tests, "ER_gene_tests_ALL")

    # ==========================================================
    # 7. SELECT ALL QUALIFYING GENES; KEEP FALLBACK DESCRIPTIVE
    # ==========================================================
    # No top-N selection, FDR relaxation, or switching to BH on failure.
    order_rows <- function(x) x %>% dplyr::arrange(Biology_order, Q_gene, Gene)
    selected <- tests %>% dplyr::filter(Selected) %>% order_rows()
    wr(selected, "ER_selected_genes")
    wr(selected %>% dplyr::filter(Concordant_LE), "ER_selected_LE_supported")
    display <- selected
    mode <- "FDR_selected"
    if (!nrow(selected)) {
      if (ER_EMPTY_FALLBACK == "none") {
        mode <- "No_discoveries_no_heatmap"
      } else if (ER_EMPTY_FALLBACK == "leading_edge" && any(tests$Concordant_LE)) {
        display <- tests %>% dplyr::filter(Concordant_LE) %>% order_rows()
        mode <- "Descriptive_leading_edge"
      } else {
        display <- order_rows(tests)
        mode <- "Descriptive_complete_GMT"
      }
    }
    display <- display %>% dplyr::mutate(Display_mode = mode)
    wr(display, "ER_displayed_genes")
    summary_C <- tibble::tibble(
      Comparison = rcomp, Candidate_genes = nrow(tests), Tested_genes = sum(tests$Tested),
      Selected_primary = nrow(selected), Selected_BY = sum(tests$Selected_BY),
      Selected_BH = sum(tests$Selected_BH), Concordant_LE_genes = sum(tests$Concordant_LE),
      Min_tested_P = min(tests$P[tests$Tested]),
      Min_tested_Q_BY = min(tests$Q_BY[tests$Tested]), Min_tested_Q_BH = min(tests$Q_BH[tests$Tested]),
      FDR_method = FDR_METHOD, Gene_FDR = GENE_FDR, Pathway_FDR = PATHWAY_FDR,
      Display_mode = mode, Displayed_genes = nrow(display)
    )
    wr(summary_C, "ER_selection_summary")
    print(summary_C, width = Inf)
    # Component counts include each shared gene in both original sets.
    # Unique display assignments are separately preserved in row metadata.
    component_summary <- membership %>%
      dplyr::left_join(tests %>% dplyr::select(Gene, Tested, Selected, Selected_BY, Selected_BH, Preferred_direction), by = "Gene") %>%
      dplyr::group_by(Component, Component_order) %>%
      dplyr::summarise(Total_Genes = dplyr::n_distinct(Gene), Tested_Genes = sum(Tested),
                       Selected_Genes = sum(Selected), Selected_BY = sum(Selected_BY),
                       Selected_BH = sum(Selected_BH),
                       Selected_Up = sum(Selected & Preferred_direction == "Up"),
                       Selected_Down = sum(Selected & Preferred_direction == "Down"), .groups = "drop") %>%
      dplyr::mutate(Selected_Fraction = Selected_Genes / Total_Genes,
                    Selected_Fraction_Tested = dplyr::if_else(Tested_Genes > 0, Selected_Genes / pmax(Tested_Genes, 1), NA_real_))
    wr(component_summary, "ER_component_selection_summary")
    if (!nrow(display)) {
      message("No ER gene passed the prespecified FDR; full results exported. No heatmap requested.")
      return(invisible(list(plot = NULL, tests = tests, selected = selected, summary = summary_C,
                            component_summary = component_summary, comparisons = contrast_meta)))
    }

    # ==========================================================
    # 8. FIGURE 2D-STYLE ROW AND COLUMN GEOMETRY
    # ==========================================================
    # Unit-width adjacent tiles and annotations in the same coordinates.
    # Change W to resize all horizontal components, MODULE_WIDTH and
    # GENE_WIDTH to redistribute space. No extra intra-block tile gaps.
    if (is.null(H)) H <- max(4, 2.2 + 0.19 * nrow(display))
    row_meta <- display %>%
      dplyr::mutate(Display = paste0(Symbol, if (SHOW_LE_MARKS) dplyr::if_else(Concordant_LE, " \u2020", "") else ""),
                    Gap = dplyr::if_else(Biology != dplyr::lag(Biology, default = Biology[1]), MODULE_GAP, 0),
                    Y0 = dplyr::row_number() + cumsum(Gap), Y = max(Y0) + 1 - Y0)
    stopifnot(!anyDuplicated(row_meta$Gene))
    # Do not join the selection-contrast Wald onto the plotting Wald.
    # This avoids Wald.x/Wald.y and Contrast_id.x/Contrast_id.y collisions.
    row_plot <- row_meta %>% dplyr::select(Gene, Symbol, Display, Biology, Biology_order, Biology_display,
                                          Q_gene, Selected, Concordant_LE, Display_mode, Y)
    z <- full_grid %>% dplyr::filter(Gene %in% row_plot$Gene) %>%
      dplyr::left_join(contrast_meta, by = "Contrast_id") %>%
      dplyr::left_join(row_plot, by = "Gene")
    stopifnot(nrow(z) == nrow(row_plot) * nrow(contrast_meta), !anyDuplicated(z[c("Contrast_id", "Gene")]))
    wr(row_meta, "gene_labels")
    xleft <- min(contrast_meta$X) - 0.5
    xright <- max(contrast_meta$X) + 0.5
    ytop <- max(row_meta$Y) + 0.5
    ybottom <- min(row_meta$Y) - 0.5
    gene_x <- xleft - GENE_WIDTH
    module_x <- gene_x - LABEL_GAP - MODULE_WIDTH
    module_headers <- row_meta %>% dplyr::group_by(Biology, Biology_order, Biology_display) %>%
      dplyr::summarise(Ymin = min(Y) - 0.48, Ymax = max(Y) + 0.48,
                       Ymid = mean(range(Y)), .groups = "drop") %>%
      # A one-row module may be too short for two lines: use one line
      # with a smaller font; other modules use the wrapped labels.
      dplyr::mutate(N_rows = round(Ymax - Ymin - .96) + 1L,
                    Plot_label = dplyr::if_else(N_rows == 1L, Biology, Biology_display),
                    Plot_size = dplyr::if_else(N_rows == 1L, MODULE_FONT * 0.8, MODULE_FONT))
    block_headers <- contrast_meta %>% dplyr::group_by(Block) %>%
      dplyr::summarise(xmin = min(X) - 0.5, xmax = max(X) + 0.5,
                       Xmid = mean(c(xmin, xmax)), .groups = "drop")

    # ==========================================================
    # 9. DYNAMIC WALD COLOR SCALE (AS IN FIGURE 2D)
    # ==========================================================
    wald_values <- z$Wald[is.finite(z$Wald)]
    if (!length(wald_values)) stop("No finite Wald statistics for displayed ER genes.")
    WALD_OBSERVED <- range(wald_values)
    WALD_LIMITS <- WALD_OBSERVED
    if (diff(WALD_LIMITS) == 0) WALD_LIMITS <- WALD_LIMITS + c(-0.01, 0.01)
    lo <- ceiling(WALD_LIMITS[1]); hi <- floor(WALD_LIMITS[2])
    ints <- if (lo <= hi) seq.int(lo, hi) else numeric(0)
    WALD_BREAKS <- if (length(ints) > MAX_WALD_BREAKS) {
      ints[round(seq(1, length(ints), length.out = MAX_WALD_BREAKS))]
    } else ints
    if (0 %in% ints && !0 %in% WALD_BREAKS && length(WALD_BREAKS) > 2L) {
      idx <- seq.int(2L, length(WALD_BREAKS) - 1L)
      WALD_BREAKS[idx[which.min(abs(WALD_BREAKS[idx]))]] <- 0
    }
    WALD_BREAKS <- sort(unique(WALD_BREAKS))
    # Use decimal endpoints only in the exceptional case of no integers.
    if (!length(WALD_BREAKS)) WALD_BREAKS <- WALD_LIMITS
    legend_accuracy <- if (all(WALD_BREAKS == round(WALD_BREAKS))) 1 else NULL
    wr(tibble::tibble(Wald_observed_min = WALD_OBSERVED[1], Wald_observed_max = WALD_OBSERVED[2],
                      Wald_scale_min = WALD_LIMITS[1], Wald_scale_max = WALD_LIMITS[2],
                      Legend_breaks = paste(WALD_BREAKS, collapse = "; ")), "Wald_scale")

    # ==========================================================
    # 10. CAPTION AND FIGURE ID (FORMAL VS DESCRIPTIVE)
    # ==========================================================
    id <- switch(mode, FDR_selected = "Fig4C_ER_selected_genes",
                 Descriptive_leading_edge = "Fig4C_ER_leading_edge_descriptive",
                 Descriptive_complete_GMT = "Fig4C_ER_complete_signature_descriptive")
    caption <- if (mode == "FDR_selected") {
      paste0("Genes selected in Resistance vs TAK (", FDR_METHOD, " q < ", GENE_FDR,
             "; complete curated ER gene family).")
    } else {
      paste0("Descriptive ", if (mode == "Descriptive_leading_edge") "leading-edge subset" else "complete ER signature",
             ": 0 of ", nrow(tests), " candidate genes passed ", FDR_METHOD, " q < ", GENE_FDR,
             " in Resistance vs TAK (", sum(tests$Tested), " tested).")
    }
    caption <- paste(caption, "Tiles show original DESeq2 Wald statistics. Other contrasts descriptive; gray = unavailable.",
                     if (SHOW_LE_MARKS) paste0("\u2020 directionally concordant pathway leading edge (pathway q < ",
                                                PATHWAY_FDR, "); not gene-level significance.") else "")
    caption <- stringr::str_wrap(caption, width = max(25, floor(W * 12)))

    # ==========================================================
    # 11. PUBLICATION-READY HEATMAP: FIGURE 2D STYLING
    # ==========================================================
    p <- ggplot2::ggplot() +
      ggplot2::geom_tile(data = z, ggplot2::aes(X, Y, fill = Wald),
                         width = 1, height = 1, colour = "white", linewidth = 0.12) +
      ggplot2::geom_rect(data = module_headers,
                         ggplot2::aes(xmin = module_x, xmax = module_x + MODULE_WIDTH,
                                      ymin = Ymin, ymax = Ymax), fill = "#F1F3F5", colour = NA) +
      ggplot2::geom_text(data = module_headers, ggplot2::aes(x = module_x + .15, y = Ymid,
                         label = Plot_label, size = Plot_size), hjust = 0, vjust = .5,
                         fontface = "bold", lineheight = .9, colour = "#303B45") +
      ggplot2::scale_size_identity() +
      ggplot2::geom_text(data = row_meta, ggplot2::aes(x = gene_x, y = Y, label = Display),
                         hjust = 0, size = GENE_FONT, fontface = "italic", colour = "#20252A") +
      ggplot2::geom_segment(data = block_headers, ggplot2::aes(x = xmin + .06, xend = xmax - .06),
                            y = ytop + .14, yend = ytop + .14, colour = "#8B949E", linewidth = .32) +
      ggplot2::geom_text(data = block_headers, ggplot2::aes(x = Xmid, label = Block),
                         y = ytop + .78, size = MODEL_FONT, fontface = "bold", colour = "#20252A") +
      ggplot2::annotate("segment", x = xleft, xend = xright, y = ytop + 1.48, yend = ytop + 1.48,
                         colour = unname(species_colors["Mouse"]), linewidth = 1.15) +
      ggplot2::annotate("text", x = mean(c(xleft, xright)), y = ytop + 2.08,
                         label = paste("Mouse |", model), size = SPECIES_FONT, fontface = "bold", colour = "#20252A") +
      ggplot2::scale_fill_gradient2(low = blue, mid = white, high = red, midpoint = 0,
                                   limits = WALD_LIMITS, breaks = WALD_BREAKS,
                                   labels = scales::label_number(accuracy = legend_accuracy),
                                   na.value = MISSING_COLOR, name = "Wald statistic") +
      ggplot2::scale_x_continuous(breaks = contrast_meta$X, labels = contrast_meta$Contrast_label,
                                 limits = c(module_x - .25, xright + .12), expand = ggplot2::expansion(mult = 0)) +
      ggplot2::scale_y_continuous(breaks = NULL, limits = c(ybottom, ytop + 2.65), expand = ggplot2::expansion(mult = 0)) +
      ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "left",
                   barwidth = grid::unit(3.8, "cm"), barheight = grid::unit(.42, "cm"), ticks = TRUE)) +
      base_theme + ggplot2::theme(
        panel.border = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        axis.title = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.line = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(size = X_FONT, angle = 45, hjust = 1, vjust = 1,
                                           colour = "#20252A", margin = ggplot2::margin(t = 3)),
        plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
        legend.position = "bottom", legend.title = ggplot2::element_text(size = LEGEND_FONT + 1, face = "bold"),
        legend.text = ggplot2::element_text(size = LEGEND_FONT), legend.margin = ggplot2::margin(0, 0, 0, 0),
        plot.caption = ggplot2::element_text(size = CAPTION_FONT, hjust = 0, lineheight = 1.1,
                                            margin = ggplot2::margin(t = 5)),
        plot.caption.position = "plot", plot.margin = ggplot2::margin(6, 7, 5, 7)
      ) + ggplot2::labs(title = NULL, subtitle = NULL, x = NULL, y = NULL, caption = caption)

    # ==========================================================
    # 12. EXPLICIT VECTOR PDF AND AUDIT EXPORTS
    # ==========================================================
    save_pdf(file.path(plot_dir, paste0(id, ".pdf")), plot = p, device = "pdf",
                    width = W, height = H, units = "in", bg = "white", limitsize = FALSE)
    readr::write_csv(z, file.path(out, paste0(id, "_data.csv")))
    wr(tibble::tibble(Figure_id = id, Display_mode = mode, Width_in = W, Height_in = H,
                      Module_width = MODULE_WIDTH, Gene_width = GENE_WIDTH, Label_gap = LABEL_GAP,
                      Max_Wald_breaks = MAX_WALD_BREAKS, Show_LE_marks = SHOW_LE_MARKS), "plot_parameters")
    preview_plot(p)
    message("Figure 4C complete: ", id, "; selected = ", nrow(selected),
            "; displayed = ", nrow(display), "; output = ", out)
    invisible(list(plot = p, data = z, tests = tests, selected = selected, displayed = display,
                   summary = summary_C, component_summary = component_summary, membership = membership,
                   comparisons = contrast_meta, row_labels = row_meta, leading_edges = le,
                   Wald_limits = WALD_LIMITS, Wald_breaks = WALD_BREAKS, display_mode = mode))
  }

  # ============================================================
  # 13. RUN FIGURE 4C (EDIT FORMATTING HERE)
  # ============================================================
  fig4C <- run_fig4C(
    GENE_FDR = 0.05,
    FDR_METHOD = "BY",
    ER_EMPTY_FALLBACK = "all",
    W = 4, H = 7,
    BLOCK_GAP = 0.30, MODULE_GAP = 0.18,
    MODULE_WIDTH = 1.6, GENE_WIDTH = 1.4, LABEL_GAP = 0.10,
    MODULE_FONT = 2.9, GENE_FONT = 2.7,
    X_FONT = 7.7, MAX_WALD_BREAKS = 5L,
    SHOW_LE_MARKS = FALSE
  )

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
