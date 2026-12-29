# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig5C"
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
  # FIGURE 5C | Nucleic-acid sensing gene-level concordance
  # Horizontal version of Fig5C_publication.R.
  # Genes are columns; treatment comparisons are rows.
  # SHOW_LE_ANNOTATIONS controls display only, not testing or exports.
  # Shared dependencies are sourced automatically. No DESeq2 refit or fgsea rerun.
  # Both direct contrasts share Combo: directional intersection-union
  # testing, not independent replication and not a synergy test.
  # ============================================================
  run_fig5C <- function(
      MOUSE_GMT = NULL,
      GENE_FDR = 0.05, GENE_FDR_METHOD = "BY",
      EMPTY_FALLBACK = c("all", "leading_edge", "none"),
      W = NULL, H = 4.8, COLUMN_WIDTH = 0.30,
      MIN_WIDTH = 7.6, GENE_ANGLE = 90, MODULE_ANGLE = NULL,
      SHOW_LE_ANNOTATIONS = TRUE,
      BLOCK_GAP = 0.25, MODULE_GAP = 0.16,
      MODULE_FONT = 9, GENE_FONT = 9, BLOCK_FONT = 9, X_FONT = 9,
      COMPACT_HEADERS = TRUE,
      LEGEND_WIDTH = 3.8, LEGEND_HEIGHT = 0.40,
      SHOW_CAPTION = TRUE,
      ID = "Fig5C_nucleic_acid_genes_horizontal"
  ) {
    EMPTY_FALLBACK <- match.arg(EMPTY_FALLBACK)
    GENE_FDR_METHOD <- match.arg(GENE_FDR_METHOD, c("BY", "BH"))
    stopifnot(GENE_FDR > 0, GENE_FDR < 1,
              is.null(W) || (length(W) == 1L && is.finite(W) && W > 0),
              length(H) == 1L && is.finite(H) && H > 0,
              COLUMN_WIDTH > 0, MIN_WIDTH > 0,
              length(GENE_ANGLE) == 1L && is.finite(GENE_ANGLE) && GENE_ANGLE >= 0 && GENE_ANGLE <= 90,
              is.null(MODULE_ANGLE) || (length(MODULE_ANGLE) == 1L && is.finite(MODULE_ANGLE) && MODULE_ANGLE >= 0 && MODULE_ANGLE <= 90),
              is.logical(SHOW_LE_ANNOTATIONS), length(SHOW_LE_ANNOTATIONS) == 1L, !is.na(SHOW_LE_ANNOTATIONS),
              BLOCK_GAP >= 0, MODULE_GAP >= 0,
              all(c(MODULE_FONT, GENE_FONT, BLOCK_FONT, X_FONT,
                    LEGEND_WIDTH, LEGEND_HEIGHT) > 0))
    wr <- function(x, id) readr::write_csv(x, file.path(out, paste0(id, ".csv")))
    # Shared exporter preserves the original PDF dimensions and background.
    export <- export_white_panel

    # 1. Exact mouse model from Figure 4; exclude resistance here.
    rmeta <- dplyr::filter(meta, Species == "Mouse", Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L) stop("Expected exactly one mouse Resistance vs TAK contrast to identify model.")
    accession <- rmeta$Dataset[[1]]; model <- rmeta$Model[[1]]
    md <- dplyr::filter(meta, Species == "Mouse", Dataset == accession, Model == model)
    contrasts <- tibble::tribble(
      ~Arm, ~Numerator, ~Denominator, ~Label, ~Block,
      "TV", "TAK", "Vehicle", "TAK / Veh", "Versus vehicle",
      "DV", "TDM1", "Vehicle", "TDM1 / Veh", "Versus vehicle",
      "CV", "Combo", "Vehicle", "Combo / Veh", "Versus vehicle",
      "CT", "Combo", "TAK", "Combo / TAK", "Versus monotherapy",
      "CD", "Combo", "TDM1", "Combo / TDM1", "Versus monotherapy"
    ) %>% dplyr::left_join(dplyr::select(md, Numerator, Denominator, Comparison),
                           by = c("Numerator", "Denominator"))
    stopifnot(nrow(contrasts) == 5L, !anyDuplicated(contrasts$Arm),
              !anyDuplicated(stats::na.omit(contrasts$Comparison)))
    wr(contrasts, "Fig5C_horizontal_comparison_inventory")
    spec <- function(x) dplyr::mutate(x, Key = canon(Pathway))

    # 2. Horizontal heatmap renderer: wrapped headers and equal tile widths.
    heat5C <- function(z, rows, cm, caption, plot_width, module_angle) {
      stopifnot(!anyDuplicated(rows$Row), !anyDuplicated(z[c("Row", "Arm")]))
      finite <- z$Wald[is.finite(z$Wald)]
      if (!length(finite)) stop("No finite Wald statistics for displayed genes; inspect rank inventory.")
      lim <- range(finite)
      scale_info <- figure_observed_scale(lim)
      lim <- scale_info$limits
      br <- scale_info$breaks
      fmt <- scale_info$formatter
      block_labels <- if (COMPACT_HEADERS) c(
        "Versus vehicle" = "vs.\nvehicle", "Versus monotherapy" = "vs. single\nagents") else c(
        "Versus vehicle" = "Versus\nvehicle", "Versus monotherapy" = "Versus\nmonotherapy")
      module_labels <- c("cGAS-STING" = "cGAS-\nSTING", "ZBP1" = "ZBP1",
        "Inflammasome" = "Inflammasome", "MAVS" = "MAVS",
        "mtDNA-associated" = "mtDNA", "mt-dsRNA-associated" = "mt-dsRNA")
      z <- z %>% dplyr::mutate(
        Wald = dplyr::if_else(is.finite(Wald), Wald, NA_real_),
        Row = factor(Row, levels = rows$Row),
        Biology = factor(Biology, levels = unique(as.character(rows$Biology))),
        Arm = factor(Arm, levels = rev(cm$Arm)),
        Block = factor(Block, levels = unique(cm$Block)))
      p <- ggplot2::ggplot(z, ggplot2::aes(Row, Arm)) +
        ggplot2::geom_tile(ggplot2::aes(fill = Wald), colour = "white", linewidth = .18) +
        ggplot2::facet_grid(Block ~ Biology, scales = "free", space = "free", switch = "y",
          labeller = ggplot2::labeller(Block = ggplot2::as_labeller(block_labels),
                                       Biology = ggplot2::as_labeller(module_labels))) +
        ggplot2::scale_x_discrete(labels = stats::setNames(rows$Display, rows$Row),
          expand = ggplot2::expansion(add = 0)) +
        ggplot2::scale_y_discrete(
          labels = stats::setNames(cm$Label, cm$Arm),
          position = "right",
          expand = ggplot2::expansion(add = 0)
        ) +
        ggplot2::scale_fill_gradient2(low = teal, mid = "white", high = purple,
          midpoint = 0, limits = lim, breaks = br, labels = fmt,
          na.value = "#E5E5E5", name = "Wald statistic") +
        ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "left",
          barwidth = grid::unit(LEGEND_WIDTH, "cm"), barheight = grid::unit(LEGEND_HEIGHT, "cm"))) +
        base_theme + ggplot2::theme(
          plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
          panel.background = ggplot2::element_rect(fill = "white", colour = NA),
          plot.background = ggplot2::element_rect(fill = "white", colour = NA),
          panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
          axis.title = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
          axis.line = ggplot2::element_blank(),
          axis.text.x = ggplot2::element_text(angle = GENE_ANGLE,
            hjust = if (GENE_ANGLE == 0) .5 else 1, vjust = if (GENE_ANGLE == 90) .5 else 1,
            size = GENE_FONT, face = "italic", colour = "#20252A", margin = ggplot2::margin(t = 5)),
          axis.text.y.left = ggplot2::element_blank(),

          axis.text.y.right = ggplot2::element_text(
            hjust = 0,
            size = X_FONT,
            colour = "#20252A",
            margin = ggplot2::margin(l = 5)
          ),
          strip.placement = "outside",
          strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
          strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", size = BLOCK_FONT,
            colour = "#303B45", lineheight = .95, margin = ggplot2::margin(2, 4, 2, 4)),
          strip.text.x.top = ggplot2::element_text(angle = module_angle, face = "bold", size = MODULE_FONT, colour = "#303B45",
            hjust = .5, lineheight = .95, margin = ggplot2::margin(4, 1, 4, 1)),
          panel.spacing.x = grid::unit(MODULE_GAP, "cm"), panel.spacing.y = grid::unit(BLOCK_GAP, "cm"),
          legend.position = "bottom", legend.title = ggplot2::element_text(size = 9),
          legend.text = ggplot2::element_text(size = 9),
          legend.margin = ggplot2::margin(0, 0, 0, 0), legend.box.margin = ggplot2::margin(0, 0, 0, 0),
          legend.box.spacing = grid::unit(.12, "cm"),
          plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.1),
          plot.caption.position = "plot", plot.margin = ggplot2::margin(7, 10, 7, 8)) +
        ggplot2::labs(x = NULL, y = NULL, caption = if (SHOW_CAPTION)
          stringr::str_wrap(caption, width = max(45L, floor(plot_width * 12))) else NULL)
      list(plot = p, data = z, limits = lim, breaks = br)
    }

    # 3. Curated GMT and full candidate universe.
    if (is.null(MOUSE_GMT)) {
      dirs <- c(file.path(root_dir, "data", "genesets"), file.path(root_dir, "genesets"))
      files <- unlist(lapply(dirs, function(x) file.path(x, c("24_11.27_MT-SpaceBio_Pathways_Ms_Recent(1).gmt",
                      "24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt"))), use.names = FALSE)
      files <- files[file.exists(files)]
      if (!length(files)) stop("Mouse curated GMT not found; set MOUSE_GMT explicitly.")
      gmt_file <- files[1]
    } else gmt_file <- MOUSE_GMT
    stopifnot(file.exists(gmt_file))
    gs <- fgsea::gmtPathways(gmt_file); names(gs) <- canon(names(gs))
    stopifnot(!anyDuplicated(names(gs)))
    # Specific mechanistic subgroups, no redundant parent sets.
    paths <- spec(tibble::tribble(~Pathway, ~Biology,
      "mtDNA/dsRNA Innate Immune: cGAS-STING", "cGAS-STING",
      "mtDNA/dsRNA Innate Immune: ZBP1", "ZBP1",
      "mtDNA/dsRNA Innate Immune: Inflammasome", "Inflammasome",
      "mtDNA/dsRNA Innate Immune: MAVS singlesome", "MAVS",
      "mtDNA/dsRNA Innate Immune: mtDNA", "mtDNA-associated",
      "mtDNA/dsRNA Innate Immune: mtdsRNA", "mt-dsRNA-associated"))
    if (!all(paths$Key %in% names(gs))) stop("Missing GMT pathways: ", paste(paths$Pathway[!paths$Key %in% names(gs)], collapse = "; "))
    member <- purrr::map_dfr(seq_len(nrow(paths)), function(i) {
      g <- trimws(gs[[paths$Key[i]]]); g <- g[!is.na(g) & nzchar(g)]
      tibble::tibble(Gene_key = toupper(g), Symbol = g, Key = paths$Key[i], Biology = paths$Biology[i], Priority = i)
    }) %>% dplyr::distinct(Gene_key, Key, .keep_all = TRUE)
    # One display row per gene, assign to first prespecified specific module.
    gene_rows <- member %>% dplyr::arrange(Priority, Gene_key) %>% dplyr::distinct(Gene_key, .keep_all = TRUE)
    stopifnot(nrow(gene_rows) > 0L)
    wr(member, "Fig5C_horizontal_GMT_membership")
    wr(tibble::tibble(GMT = gmt_file, Dataset = accession, Model = model, FDR = GENE_FDR,
                      Method = GENE_FDR_METHOD, Fallback = EMPTY_FALLBACK,
                      Show_LE_annotations = SHOW_LE_ANNOTATIONS), "Fig5C_horizontal_parameters")
    rank_status <- list(); ranks <- list()
    for (i in seq_len(nrow(contrasts))) {
      arm <- contrasts$Arm[i]; cc <- contrasts$Comparison[i]
      rr <- tryCatch({
        if (is.na(cc)) stop("Comparison unavailable")
        x <- read_rank(cc) %>% dplyr::transmute(Gene_key = toupper(trimws(Gene)), Wald = stat)
        stopifnot(!anyDuplicated(x$Gene_key));
        dplyr::filter(x, !is.na(Gene_key), nzchar(Gene_key), is.finite(Wald))
      }, error = function(e) {
        rank_status[[arm]] <<- tibble::tibble(Arm = arm, Comparison = cc, Status = conditionMessage(e))
        NULL
      })
      if (!is.null(rr)) {
        rank_status[[arm]] <- tibble::tibble(Arm = arm, Comparison = cc, Status = "Available")
        ranks[[arm]] <- dplyr::mutate(rr, Arm = arm)
      }
    }
    wr(dplyr::bind_rows(rank_status), "Fig5C_horizontal_rank_inventory")
    if (!all(c("CT", "CD") %in% names(ranks))) stop("Both direct-contrast rank files are required.")
    rank_dat <- dplyr::bind_rows(ranks)
    all_wald <- tidyr::expand_grid(Gene_key = gene_rows$Gene_key, Arm = contrasts$Arm) %>%
      dplyr::left_join(rank_dat, by = c("Gene_key", "Arm")) %>%
      dplyr::mutate(Tested = is.finite(Wald), P_up = ifelse(Tested, stats::pnorm(Wald, lower.tail = FALSE), 1),
                    P_down = ifelse(Tested, stats::pnorm(Wald), 1))
    tests <- all_wald %>% dplyr::filter(Arm %in% c("CT", "CD")) %>%
      dplyr::group_by(Gene_key) %>% dplyr::summarise(Both_tested = all(Tested),
        P_up_both = max(P_up), P_down_both = max(P_down), .groups = "drop") %>%
      dplyr::mutate(P = pmin(1, 2 * pmin(P_up_both, P_down_both)),
        Q_BY = stats::p.adjust(P, "BY"), Q_BH = stats::p.adjust(P, "BH"),
        Q_gene = if (GENE_FDR_METHOD == "BY") Q_BY else Q_BH,
        Direction = dplyr::case_when(P_up_both < P_down_both ~ "Up", P_down_both < P_up_both ~ "Down", TRUE ~ "Tie"),
        Selected = Both_tested & Q_gene < GENE_FDR) %>% dplyr::left_join(gene_rows, by = "Gene_key")
    # Leading edges are annotation only: significant pathway, same sign as gene.
    direct_ids <- stats::na.omit(contrasts$Comparison[contrasts$Arm %in% c("CT", "CD")])
    le_src <- d %>% dplyr::filter(Species == "Mouse", Dataset == accession, Model == model,
      Comparison %in% direct_ids, Key %in% paths$Key, is.finite(Q), Q < FDR, is.finite(NES))
    le <- lead(le_src) %>% dplyr::mutate(Gene_key = toupper(trimws(Gene))) %>%
      dplyr::inner_join(dplyr::select(contrasts, Comparison, Arm), by = "Comparison") %>%
      dplyr::inner_join(dplyr::select(member, Gene_key, Key), by = c("Gene_key", "Key")) %>%
      dplyr::inner_join(dplyr::select(all_wald, Gene_key, Arm, Wald), by = c("Gene_key", "Arm")) %>%
      dplyr::filter(is.finite(Wald), sign(Wald) == sign(NES), Wald != 0) %>%
      dplyr::distinct(Gene_key, Arm, Key, .keep_all = TRUE)
    lec <- le %>% dplyr::distinct(Gene_key, Arm) %>% dplyr::count(Gene_key, name = "LE_contrasts")
    tests <- tests %>% dplyr::left_join(lec, by = "Gene_key") %>%
      dplyr::mutate(LE_contrasts = tidyr::replace_na(LE_contrasts, 0L))
    wr(tests, "Fig5C_horizontal_gene_tests_ALL"); wr(le, "Fig5C_horizontal_leading_edge_support")
    wr(all_wald, "Fig5C_horizontal_ALL_Wald")
    wr(tibble::tibble(Candidate_genes = nrow(tests), Both_tested = sum(tests$Both_tested),
      BY_discoveries = sum(tests$Both_tested & tests$Q_BY < GENE_FDR),
      BH_discoveries = sum(tests$Both_tested & tests$Q_BH < GENE_FDR)), "Fig5C_horizontal_selection_summary")
    chosen <- dplyr::filter(tests, Selected)
    mode <- "selected"
    if (!nrow(chosen)) {
      if (EMPTY_FALLBACK == "none") {
        message("No genes pass the prespecified gene-level FDR; tests exported.")
        return(invisible(list(plot = NULL, tests = tests, mode = "none", contrasts = contrasts)))
      }
      mode <- paste0("descriptive_", EMPTY_FALLBACK)
      chosen <- if (EMPTY_FALLBACK == "all") tests else dplyr::filter(tests, LE_contrasts > 0)
      if (!nrow(chosen)) {
        message("No genes eligible for the requested descriptive fallback; tests exported.")
        return(invisible(list(plot = NULL, tests = tests, mode = mode, contrasts = contrasts)))
      }
    }
    rows <- chosen %>% dplyr::arrange(Priority, P, Gene_key) %>%
      dplyr::mutate(Row = Gene_key, Display = if (SHOW_LE_ANNOTATIONS)
                      paste0(Symbol, ifelse(LE_contrasts == 2L, " [2]", ifelse(LE_contrasts == 1L, " [1]", ""))) else Symbol,
                    Biology = factor(Biology, levels = unique(paths$Biology))) %>%
      dplyr::select(Row, Display, Biology)
    z <- all_wald %>% dplyr::filter(Gene_key %in% rows$Row) %>% dplyr::mutate(Row = Gene_key) %>%
      dplyr::left_join(rows, by = "Row") %>% dplyr::left_join(contrasts, by = "Arm")
    cap <- paste0(if (mode == "selected") paste0("Genes with concordant combination-versus-monotherapy responses (", GENE_FDR_METHOD, " q < ", GENE_FDR, "). ") else
      paste0("Descriptive ", EMPTY_FALLBACK, " signature; no genes passed ", GENE_FDR_METHOD, " q < ", GENE_FDR, ". "),
      if (SHOW_LE_ANNOTATIONS) paste0("[1]/[2] = leading-edge support in one/two direct contrasts (Wald and NES signs agree within contrast; pathway q < ", FDR, "), not gene significance. ") else "",
      "Gray = unavailable Wald statistic. Normal-reference Wald p-values; shared treatment arm, no independent replication or synergy claim.")
    # Expand width with gene count rather than height. Rotate module headers
    # automatically if a narrow module would clip its title.
    w <- if (is.null(W)) max(MIN_WIDTH, 2.5 + COLUMN_WIDTH * nrow(rows)) else W
    h <- H
    module_counts <- table(as.character(rows$Biology))
    # Estimate available width per gene after reserving row labels and strips.
    tile_width <- max(0.05, (w - 2.3 - (length(module_counts)-1) * MODULE_GAP / 2.54) / nrow(rows))
    module_names <- c("cGAS-STING" = "cGAS-STING", "ZBP1" = "ZBP1", "Inflammasome" = "Inflammasome",
                      "MAVS" = "MAVS", "mtDNA-associated" = "mtDNA", "mt-dsRNA-associated" = "mt-dsRNA")
    needed_width <- nchar(unname(module_names[names(module_counts)])) * MODULE_FONT * .65 / 72 + .12
    module_angle <- if (!is.null(MODULE_ANGLE)) MODULE_ANGLE else
      if (any(tile_width * as.numeric(module_counts) < needed_width)) 90 else 0
    id <- paste0(ID, "_", mode)
    wr(chosen, "Fig5C_horizontal_displayed_genes")
    wr(rows, "Fig5C_horizontal_row_labels")
    p <- heat5C(z, rows, contrasts, cap, w, module_angle)
    export(p$plot, id, p$data, w, h)
    wr(tibble::tibble(Min = p$limits[1], Max = p$limits[2],
      Breaks = paste(p$breaks, collapse = ";"),
      Width = w, Height = h, Module_angle = module_angle,
      Gene_angle = GENE_ANGLE, Show_LE_annotations = SHOW_LE_ANNOTATIONS), "Fig5C_horizontal_scale")
    message("Figure 5C mode: ", mode, "; genes displayed: ", nrow(rows),
            "; formal discoveries: ", sum(tests$Selected))
    preview_plot(p$plot)
    invisible(c(p, list(tests = tests, mode = mode, contrasts = contrasts,
                       membership = member, displayed = chosen)))
  }

  # Run Figure 5C only.
  fig5C <- run_fig5C(
    W = 17.5, H = 3.5, COLUMN_WIDTH = 0.30,
    MIN_WIDTH = 7.6, GENE_ANGLE = 45, MODULE_ANGLE = 0,
    SHOW_LE_ANNOTATIONS = FALSE,
    BLOCK_GAP = 0.32, MODULE_GAP = 0.16,
    MODULE_FONT = 14, GENE_FONT = 14, BLOCK_FONT = 14, X_FONT = 14,
    COMPACT_HEADERS = TRUE
  )

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
