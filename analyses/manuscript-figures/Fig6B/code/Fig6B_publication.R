# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig6B"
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
  # Figure 6B | Recurrent same-pathway ortholog candidates
  # ============================================================

  # Explicit orthology is required. Case normalization is WITHIN each species
  # only; human and mouse genes are linked exclusively by the curated pair table.
  # No Fisher/hypergeometric claim: leading edges are selected and correlated.
  run_fig6B <- function(ORTHO_FILE = file.path(root_dir, "data", "genesets", "human_mouse_one_to_one_orthologs.csv"),
    ORTHO_SOURCE = NA_character_, MIN_MODELS = 3L, EMPTY_FALLBACK = c("all", "none"),
    W = 8.5, H = NULL, ROW_HEIGHT = .23, SHOW_CAPTION = TRUE,
    ID = "Fig6B_conserved_candidates") {
    EMPTY_FALLBACK <- match.arg(EMPTY_FALLBACK)
    x <- f6_inputs(); rows <- dplyr::filter(f6_rows(), Biology == "MITRA")
    stopifnot(length(MIN_MODELS) == 1L, is.finite(MIN_MODELS), MIN_MODELS == as.integer(MIN_MODELS), MIN_MODELS >= 1, MIN_MODELS <= x$nmodels)
    if (!file.exists(ORTHO_FILE)) {
      alt <- file.path(root_dir, "genesets", basename(ORTHO_FILE))
      if (file.exists(alt)) ORTHO_FILE <- alt else stop("Missing explicit one-to-one ortholog CSV: ", ORTHO_FILE)
    }
    ortho <- readr::read_csv(ORTHO_FILE, show_col_types = FALSE, col_types = readr::cols(.default = readr::col_character()))
    if (!all(c("Human", "Mouse") %in% names(ortho))) stop("Orthology CSV requires Human, Mouse columns.")
    ortho <- ortho %>% dplyr::transmute(Human = trimws(Human), Mouse = trimws(Mouse),
      H_key = toupper(Human), M_key = toupper(Mouse)) %>% dplyr::distinct()
    if (!nrow(ortho) || anyNA(ortho) || any(!nzchar(ortho$H_key)) || any(!nzchar(ortho$M_key)) ||
        anyDuplicated(ortho$H_key) || anyDuplicated(ortho$M_key)) stop("Invalid or non-1:1 ortholog table; resolve duplicates/empty symbols upstream.")
    readr::write_csv(tibble::tibble(File = normalizePath(ORTHO_FILE), MD5 = unname(tools::md5sum(ORTHO_FILE)),
      Resource_release = ORTHO_SOURCE, Pairs = nrow(ortho), Pathway_FDR = FDR, Q_column = FDR_COLUMN,
      Min_models = MIN_MODELS), file.path(out, paste0(ID, "_orthology_provenance.csv")))
    if (is.na(ORTHO_SOURCE) || !nzchar(ORTHO_SOURCE)) warning("Record the orthology resource and release in ORTHO_SOURCE before publication.")
    get_edges <- function(cm) {
      xx <- d %>% dplyr::filter(Comparison %in% cm$Comparison, Key %in% rows$Key,
         is.finite(Q), Q >= 0, Q < FDR, NES < 0)
      lead(xx)
    }
    he <- get_edges(x$h) %>% dplyr::mutate(H_key = toupper(trimws(Gene))) %>%
      dplyr::left_join(dplyr::select(x$h, Comparison, Model_id, Drug, Time, Unmatched), by = "Comparison")
    me <- get_edges(x$m) %>% dplyr::mutate(M_key = toupper(trimws(Gene)))
    # The pathway inventory includes nonsignificant and missing comparisons.
    readr::write_csv(f6_grid(x$h, rows), file.path(out, paste0(ID, "_human_pathway_audit.csv")))
    readr::write_csv(f6_grid(x$m, rows), file.path(out, paste0(ID, "_mouse_pathway_audit.csv")))
    ha <- dplyr::left_join(he, ortho, by = "H_key")
    ma <- dplyr::left_join(me, ortho, by = "M_key")
    readr::write_csv(ha, file.path(out, paste0(ID, "_human_edge_mapping.csv")))
    readr::write_csv(ma, file.path(out, paste0(ID, "_mouse_edge_mapping.csv")))
    coverage <- dplyr::bind_rows(
      tibble::tibble(Species = "Human", Memberships = nrow(ha), Mapped = sum(!is.na(ha$Mouse)),
        Unique_genes = dplyr::n_distinct(ha$H_key), Unique_mapped = dplyr::n_distinct(ha$H_key[!is.na(ha$Mouse)])),
      tibble::tibble(Species = "Mouse", Memberships = nrow(ma), Mapped = sum(!is.na(ma$Human)),
        Unique_genes = dplyr::n_distinct(ma$M_key), Unique_mapped = dplyr::n_distinct(ma$M_key[!is.na(ma$Human)]))) %>%
      dplyr::mutate(Membership_fraction = ifelse(Memberships > 0, Mapped/Memberships, NA_real_),
        Unique_fraction = ifelse(Unique_genes > 0, Unique_mapped/Unique_genes, NA_real_))
    readr::write_csv(coverage, file.path(out, paste0(ID, "_orthology_coverage.csv")))
    # Same ortholog pair AND same curated pathway in both species.
    shared <- ha %>% dplyr::filter(!is.na(Mouse)) %>%
      dplyr::semi_join(dplyr::filter(ma, !is.na(Human)), by = c("H_key", "M_key", "Key")) %>%
      dplyr::distinct(Human, Mouse, H_key, M_key, Key, Model_id, Comparison, .keep_all = TRUE)
    readr::write_csv(shared, file.path(out, paste0(ID, "_shared_memberships.csv")))
    pairs <- shared %>% dplyr::group_by(Human, Mouse, Key) %>%
      dplyr::summarise(Models = dplyr::n_distinct(Model_id), Comparisons = dplyr::n_distinct(Comparison),
        Model_list = paste(sort(unique(Model)), collapse = "; "), .groups = "drop") %>%
      dplyr::left_join(rows, by = "Key") %>% dplyr::mutate(Recurrent = Models >= MIN_MODELS)
    candidates <- shared %>% dplyr::group_by(Human, Mouse) %>%
      dplyr::summarise(Models_any_path = dplyr::n_distinct(Model_id), Comparisons = dplyr::n_distinct(Comparison),
        Pathways = dplyr::n_distinct(Key), .groups = "drop") %>%
      dplyr::left_join(pairs %>% dplyr::group_by(Human, Mouse) %>%
        dplyr::summarise(Max_same_path_models = max(Models), Recurrent = any(Recurrent), .groups = "drop"), by = c("Human", "Mouse")) %>%
      dplyr::arrange(dplyr::desc(Max_same_path_models), dplyr::desc(Models_any_path), Human)
    readr::write_csv(pairs, file.path(out, paste0(ID, "_all_gene_pathway_pairs.csv")))
    readr::write_csv(candidates, file.path(out, paste0(ID, "_all_candidates.csv")))
    if (!nrow(pairs)) { message("No shared negative leading edges; audits saved."); return(invisible(list(plot = NULL, candidates = candidates, coverage = coverage))) }
    keep <- dplyr::filter(candidates, Recurrent)
    fallback <- !nrow(keep)
    if (fallback && EMPTY_FALLBACK == "none") { message("No recurrent pairs at requested threshold; audits saved."); return(invisible(list(plot = NULL, candidates = candidates, coverage = coverage))) }
    if (fallback) keep <- candidates
    z <- pairs %>% dplyr::semi_join(keep, by = c("Human", "Mouse")) %>%
      dplyr::mutate(Human = factor(Human, levels = rev(keep$Human)),
        Display = factor(Display, levels = rows$Display),
        Support = ifelse(Recurrent, "Meets recurrence threshold", "Below recurrence threshold"))
    if (is.null(H)) H <- max(3.8, 2.1 + ROW_HEIGHT*nrow(keep))
    if (H > 20) warning("Many candidates: use vector PDF or split across supplement pages; do not silently truncate.")
    cap <- paste0(if (fallback) "Descriptive fallback: no gene-pathway pair meets the recurrence threshold. " else "Genes included if any same-pathway pair meets the recurrence threshold. ",
      "Dots require negative significant leading edges (q < ", FDR, ") in mouse TAK vs vehicle and >=1 latest human contrast; size = distinct human models. Filled: >=", MIN_MODELS,
      " models in that pathway. Blank = no qualifying shared membership, not absent expression. Not gene-level significance or dependency.")
    p <- ggplot2::ggplot(z, ggplot2::aes(Display, Human)) +
      ggplot2::geom_point(ggplot2::aes(size = Models, fill = Support), shape = 21, colour = teal, stroke = .7) +
      ggplot2::scale_fill_manual(values = c("Meets recurrence threshold" = teal, "Below recurrence threshold" = "white"), name = NULL) +
      ggplot2::scale_size_area(max_size = 5.5, limits = c(0,x$nmodels), breaks = seq_len(x$nmodels), name = "Human models") +
      ggplot2::scale_x_discrete(drop = FALSE, labels = c("OXPHOS" = "OXPHOS", "MT-ribosome" = "MT-ribosome", "Cyto-ribosome biog." = "Cyto-ribosome\nbiog.", "Protein import" = "Protein\nimport")) +
      ggplot2::guides(size = ggplot2::guide_legend(order = 1, nrow = 1, override.aes = list(fill = teal)),
        fill = ggplot2::guide_legend(order = 2, nrow = 1, override.aes = list(size = 3.5))) +
      f6_theme() + ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 9),
        axis.text.x = ggplot2::element_text(size = 10), panel.grid.major.y = ggplot2::element_line(colour = "#F1F3F5", linewidth = .25)) +
      ggplot2::labs(x = NULL, y = "Human ortholog", caption = if(SHOW_CAPTION) stringr::str_wrap(cap, width = floor(W*13)) else NULL)
    plot_id <- paste0(ID, if (fallback) "_descriptive_all" else "_recurrent")
    f6_save(p, plot_id, z, W, H); preview_plot(p)
    invisible(list(plot = p, candidates = candidates, pairs = pairs, shared = shared, coverage = coverage, displayed = z))
  }

  fig6B <- run_fig6B()

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info_explicit_orthologs.txt"))
})
