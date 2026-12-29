# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig4E"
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
  # FIGURE 4E | Proliferation and genome maintenance
  # Mouse Hallmark fgsea: Resistance versus TAK
  # Shared dependencies are loaded automatically by the panel entry point.
  # No other Figure 4 scripts required.
  # ============================================================

  run_fig4E <- function(
      W = 7.0, H = 4.2,
      HALLMARK_GMT = NULL,
      MIN_SIZE = 10L, MAX_SIZE = 500L,
      SEED = 42L,
      BAR_WIDTH = 0.8,
      X_FONT = 12, Y_FONT = 12, STRIP_FONT = 12,
      SHOW_STARS = TRUE, GROUP_STRIPS = TRUE,
      ID = "Fig4E_proliferation_control"
  ) {
    for (pkg in c("dplyr", "tibble", "readr", "ggplot2", "fgsea", "BiocParallel")) {
      if (!requireNamespace(pkg, quietly = TRUE)) stop("Required package missing: ", pkg)
    }
    for (obj in c("root_dir", "out", "meta", "read_rank", "base_theme", "teal", "purple")) {
      if (!exists(obj, inherits = TRUE)) stop("Source 00-figure-helpers.R first; missing: ", obj)
    }
    stopifnot(W > 0, H > 0, MIN_SIZE >= 1L, MAX_SIZE >= MIN_SIZE,
              BAR_WIDTH > 0, BAR_WIDTH <= 1)
    wr <- function(dat, suffix) {
      readr::write_csv(dat, file.path(out, paste0(ID, suffix, ".csv")))
    }

    # ----------------------------------------------------------
    # 1. Prespecified six-pathway test family
    # Keep DNA repair and both MYC signatures regardless of NES/q.
    # ----------------------------------------------------------
    spec <- tibble::tribble(
      ~Key,                  ~Display,          ~Biology,
      "E2F_TARGETS",         "E2F",             "Proliferative programs",
      "MYC_TARGETS_V1",      "MYC v1",          "Proliferative programs",
      "MYC_TARGETS_V2",      "MYC v2",          "Proliferative programs",
      "G2M_CHECKPOINT",      "G2M",             "Proliferative programs",
      "MITOTIC_SPINDLE",     "Mitotic\nspindle", "Proliferative programs",
      "DNA_REPAIR",          "DNA repair",      "Genome\nmaintenance"
    )
    spec$Order <- seq_len(nrow(spec))
    hallmark_key <- function(x) {
      sub("^(HALLMARK_|MHALLMARK_)", "", toupper(trimws(x)))
    }

    # ----------------------------------------------------------
    # 2. Locate the original mouse Resistance vs TAK contrast
    # ----------------------------------------------------------
    contrast <- meta |>
      dplyr::filter(Species == "Mouse", Numerator == "Resistance", Denominator == "TAK") |>
      dplyr::distinct(Comparison, Model)
    if (nrow(contrast) != 1L) stop("Expected exactly one mouse Resistance vs TAK contrast; found ", nrow(contrast))
    comp <- contrast$Comparison[[1L]]

    # ----------------------------------------------------------
    # 3. Original DESeq2 Wald ranks, no jitter or rerun of DE
    # Match gene symbols case-insensitively, as in original Fig4G.
    # ----------------------------------------------------------
    rr <- read_rank(comp) |>
      dplyr::transmute(Gene = toupper(trimws(Gene)), stat = stat) |>
      dplyr::filter(!is.na(Gene), nzchar(Gene), is.finite(stat))
    if (!nrow(rr)) stop("No finite ranked genes in ", comp)
    if (anyDuplicated(rr$Gene)) stop("Duplicate ranked gene symbols after normalization; resolve upstream.")
    stats <- stats::setNames(rr$stat, rr$Gene)
    stats <- stats[order(-stats, names(stats), method = "radix")]
    if (length(unique(stats)) < 2L) stop("Rank statistics have no variation.")
    tie_fraction <- sum(duplicated(stats[stats != 0])) / length(stats)
    message("Original ranks: ", length(stats), " genes; nonzero tie fraction: ", signif(tie_fraction, 3))
    # fgsea may still warn about ties. Input ordering is deterministic,
    # but no claim is made that tie sensitivity is eliminated.

    # ----------------------------------------------------------
    # 4. Find independent Hallmark GMT, NOT the curated SpaceBio GMT
    # Inspect actual pathway names rather than relying on filenames.
    # ----------------------------------------------------------
    if (is.null(HALLMARK_GMT)) {
      dirs <- c(file.path(root_dir, "data", "genesets"), file.path(root_dir, "genesets"))
      candidates <- unique(unlist(lapply(dirs[dir.exists(dirs)], function(x) {
        list.files(x, pattern = "\\.gmt$", full.names = TRUE, ignore.case = TRUE)
      }), use.names = FALSE))
      if (!length(candidates)) stop("No GMT files found in project genesets folders.")
      candidates <- unique(normalizePath(candidates, mustWork = TRUE))
      n_match <- vapply(candidates, function(f) {
        tryCatch(length(intersect(spec$Key, hallmark_key(names(fgsea::gmtPathways(f))))),
                 error = function(e) 0L)
      }, integer(1))
      eligible <- candidates[n_match > 0L]
      if (!length(eligible)) stop("No compatible Hallmark GMT found. Specify HALLMARK_GMT explicitly.")
      # Prefer an explicitly mouse-named file when present. Do not silently
      # choose among multiple equally plausible Hallmark collections.
      mouse_named <- grepl("mouse|mus_musculus|\\.mm\\.|^mh\\.", basename(eligible), ignore.case = TRUE)
      if (any(mouse_named)) eligible <- eligible[mouse_named]
      if (length(eligible) != 1L) {
        stop("Multiple compatible Hallmark GMT files. Set HALLMARK_GMT explicitly: ", paste(eligible, collapse = "; "))
      }
      HALLMARK_GMT <- eligible[[1L]]
    }
    if (!file.exists(HALLMARK_GMT)) stop("Missing Hallmark GMT: ", HALLMARK_GMT)
    HALLMARK_GMT <- normalizePath(HALLMARK_GMT, mustWork = TRUE)
    if (grepl("human|homo_sapiens|\\.hs\\.", basename(HALLMARK_GMT), ignore.case = TRUE) &&
        !grepl("mouse|\\.mm\\.|^mh\\.", basename(HALLMARK_GMT), ignore.case = TRUE)) {
      stop("GMT appears human rather than mouse: ", HALLMARK_GMT)
    }
    message("Hallmark GMT: ", HALLMARK_GMT, " (verify mouse collection and release).")
    gs_raw <- fgsea::gmtPathways(HALLMARK_GMT)
    gmt_key <- hallmark_key(names(gs_raw))
    if (anyDuplicated(gmt_key[gmt_key %in% spec$Key])) stop("Duplicate requested Hallmark pathway aliases in GMT.")

    # ----------------------------------------------------------
    # 5. Audit complete test-family coverage before fgsea
    # ----------------------------------------------------------
    idx <- match(spec$Key, gmt_key)
    clean <- function(g) unique(toupper(trimws(g[!is.na(g) & nzchar(trimws(g))])))
    gs <- lapply(idx, function(i) if (is.na(i)) character() else clean(gs_raw[[i]]))
    names(gs) <- spec$Key
    matched <- lapply(gs, intersect, y = names(stats))
    coverage <- spec |>
      dplyr::mutate(
        GMT_pathway = names(gs_raw)[idx],
        GMT_size = lengths(gs),
        Matched_size = lengths(matched),
        Coverage_fraction = ifelse(GMT_size > 0, Matched_size / GMT_size, NA_real_),
        Eligible = !is.na(GMT_pathway) & Matched_size >= MIN_SIZE &
          Matched_size <= MAX_SIZE & Matched_size < length(stats),
        Status = dplyr::case_when(
          is.na(GMT_pathway) ~ "Absent from GMT",
          !Eligible ~ "Outside eligible size range",
          TRUE ~ "Eligible"
        )
      )
    wr(coverage, "_pathway_coverage")
    if (!any(coverage$Eligible)) stop("No eligible Hallmark pathways; inspect coverage CSV.")
    if (any(!coverage$Eligible)) warning("Incomplete six-set test family; unavailable pathways will be shown as NA: ",
                                        paste(coverage$Key[!coverage$Eligible], collapse = ", "))
    # Use original GMT pathway identifiers to retain original fgsea naming.
    pathways <- matched[coverage$Eligible]
    names(pathways) <- coverage$GMT_pathway[coverage$Eligible]

    # ----------------------------------------------------------
    # 6. fgsea multilevel, BH within the prespecified test family
    # No significance-based filtering before testing.
    # ----------------------------------------------------------
    set.seed(SEED)
    fg <- fgsea::fgseaMultilevel(
      pathways = pathways, stats = stats,
      minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0,
      BPPARAM = BiocParallel::SerialParam()
    ) |>
      tibble::as_tibble() |>
      dplyr::mutate(
        Key = hallmark_key(pathway),
        leadingEdge = vapply(leadingEdge, paste, character(1), collapse = "; ")
      )
    if (anyDuplicated(fg$Key)) stop("Duplicate fgsea pathway results.")
    # Retain fgsea's BH-adjusted values for the tested family as in original
    # Fig4G. In the complete, finite case this is exactly six tests.
    z <- coverage |>
      dplyr::left_join(fg, by = "Key") |>
      dplyr::mutate(
        Comparison = comp,
        Model = contrast$Model[[1L]],
        Q = padj,
        Available = Eligible & is.finite(NES) & is.finite(Q),
        Status = dplyr::case_when(
          Available ~ "Tested",
          Eligible ~ "No finite fgsea result",
          TRUE ~ Status
        ),
        Direction = dplyr::case_when(NES < 0 ~ "Negative", NES >= 0 ~ "Positive", TRUE ~ NA_character_),
        Mark = dplyr::case_when(Available & Q < 0.05 ~ "**", Available & Q < 0.25 ~ "*", TRUE ~ ""),
        Display = factor(Display, levels = spec$Display),
        Biology = factor(Biology, levels = unique(spec$Biology))
      ) |>
      dplyr::arrange(Order)
    wr(z, "_ALL_results")
    wr(dplyr::select(z, dplyr::all_of(c(names(coverage), "Available"))), "_pathway_coverage")
    n_tested <- sum(is.finite(z$pval))
    wr(tibble::tibble(Comparison = comp, Hallmark_GMT = HALLMARK_GMT,
                      Requested_sets = nrow(spec), Eligible_sets = sum(coverage$Eligible),
                      Finite_pvalues = n_tested, Finite_NES_Q = sum(z$Available),
                      Ranked_genes = length(stats), Nonzero_tie_fraction = tie_fraction,
                      Min_size = MIN_SIZE, Max_size = MAX_SIZE, Seed = SEED,
                      FDR_method = "fgsea BH within tested Hallmark family"), "_analysis_parameters")
    if (!any(z$Available)) stop("No finite Hallmark NES/q results; inspect exported tables.")

    # ----------------------------------------------------------
    # 7. Publication-ready diverging vertical bar plot
    # Grey facet strips separate proliferation and DNA repair.
    # Shared NES axis; no change to the enrichment calculations.
    # ----------------------------------------------------------
    plot_data <- dplyr::filter(z, Available)
    missing_data <- dplyr::filter(z, !Available)
    yr <- range(c(0, plot_data$NES))
    span <- max(diff(yr), 1)
    pad <- max(0.35, 0.12 * span)
    ylim <- yr + c(-pad, pad)
    # Evenly spaced integer tick marks; <= 5, including zero.
    step <- max(1, ceiling((floor(ylim[2]) - ceiling(ylim[1])) / 4))
    repeat {
      breaks <- seq(ceiling(ylim[1] / step), floor(ylim[2] / step)) * step
      if (length(breaks) <= 5L) break
      step <- step + 1L
    }
    plot_data <- plot_data |>
      dplyr::mutate(Star_y = NES + ifelse(NES < 0, -1, 1) * 0.055 * span,
                    Star_vjust = ifelse(NES < 0, 1, 0))
    caption <- paste0("Mouse Hallmark signatures; Resistance vs TAK. BH across ", n_tested,
                      " tested sets.",
                      if (SHOW_STARS) " * q < 0.25; ** q < 0.05." else "",
                      if (any(!z$Available)) " NA: unavailable result." else "")
    p <- ggplot2::ggplot(z, ggplot2::aes(x = Display, y = NES)) +
      ggplot2::geom_col(data = plot_data, ggplot2::aes(fill = Direction), width = BAR_WIDTH, colour = NA) +
      ggplot2::geom_hline(yintercept = 0, colour = "#B4B4B4", linewidth = 0.6, linetype = "dashed") +
      ggplot2::scale_fill_manual(values = c(Negative = teal, Positive = purple), guide = "none") +
      ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.65)) +
      ggplot2::scale_y_continuous(breaks = breaks, expand = ggplot2::expansion(mult = 0)) +
      ggplot2::coord_cartesian(ylim = ylim) +
      base_theme +
      ggplot2::theme(
        plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
        axis.line = ggplot2::element_line(colour = "#666666", linewidth = 0.45),
        axis.ticks.x = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(size = X_FONT, colour = "#20252A", face = "bold", margin = ggplot2::margin(t = 6), lineheight = 0.95),
        axis.text.y = ggplot2::element_text(size = Y_FONT, colour = "#20252A"),
        axis.title.y = ggplot2::element_text(size = 14, face = "bold", margin = ggplot2::margin(r = 8)),
        strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
        strip.text.x = ggplot2::element_text(size = STRIP_FONT, face = "bold", colour = "#303B45", lineheight = 0.95, margin = ggplot2::margin(5, 3, 5, 3)),
        panel.spacing.x = grid::unit(0.35, "cm"),
        legend.position = "none",
        plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.05, margin = ggplot2::margin(t = 6)),
        plot.caption.position = "plot", plot.margin = ggplot2::margin(8, 10, 8, 8)
      ) +
      ggplot2::labs(x = NULL, y = "NES (Resistance vs TAK)",
                    caption = paste(strwrap(caption, width = max(40, floor(W * 13))), collapse = "\n"))
    if (GROUP_STRIPS) {
      p <- p + ggplot2::facet_grid(. ~ Biology, scales = "free_x", space = "free_x")
    }
    if (SHOW_STARS) {
      p <- p + ggplot2::geom_text(data = dplyr::filter(plot_data, Mark != ""),
        ggplot2::aes(y = Star_y, label = Mark, vjust = Star_vjust),
        size = 5, fontface = "bold", colour = "#20252A")
    }
    if (nrow(missing_data)) {
      p <- p + ggplot2::geom_text(data = missing_data, ggplot2::aes(y = 0),
        label = "NA", vjust = -0.5, size = 3, colour = "#777777")
    }

    # ----------------------------------------------------------
    # 8. Export vector PDF and underlying data
    # ----------------------------------------------------------
    save_pdf(file.path(plot_dir, paste0(ID, ".pdf")), p,
                    device = "pdf", width = W, height = H, units = "in", bg = "white")
    wr(plot_data, "_data")
    print(dplyr::select(z, Key, NES, Q, Status), n = Inf, width = Inf)
    preview_plot(p)
    invisible(list(plot = p, results = z, coverage = dplyr::select(z, dplyr::all_of(c(names(coverage), "Available"))),
                   hallmark_gmt = HALLMARK_GMT, comparison = comp))
  }

  # ============================================================
  # Run automatically when sourced. If multiple Hallmark GMTs exist,
  # edit HALLMARK_GMT below to point to your mouse Hallmark GMT.
  # ============================================================
  fig4E <- run_fig4E(
    W = 6.0, H = 4.2,
    HALLMARK_GMT = NULL,
    SHOW_STARS = TRUE,
    GROUP_STRIPS = TRUE
  )

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
