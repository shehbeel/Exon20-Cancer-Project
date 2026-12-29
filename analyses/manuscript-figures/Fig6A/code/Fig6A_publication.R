# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig6A"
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
  # Figure 6A | Cross-model directional consistency
  # ============================================================

  # Human counts are descriptive, not a pooled significance test.
  # A model can support a direction if at least one latest drug/dose contrast
  # passes FDR in that direction and none passes in the opposite direction.
  # Incomplete models are kept distinct, even if an observed contrast is significant.
  run_fig6A <- function(W = 10.5, H = 5.2, SHOW_CAPTION = TRUE,
                        ID = "Fig6A_cross_species_alignment",
                        POINT_MIN = 2.4, POINT_MAX = 7,
                        Q_FLOOR = 1e-12, SHOW_STARS = TRUE) {
    stopifnot(length(Q_FLOOR) == 1L, is.finite(Q_FLOOR),
              Q_FLOOR > 0, Q_FLOOR < .05,
              length(POINT_MIN) == 1L, length(POINT_MAX) == 1L,
              is.finite(POINT_MIN), is.finite(POINT_MAX),
              POINT_MIN > 0, POINT_MAX > POINT_MIN)
    if (!requireNamespace("patchwork", quietly = TRUE)) stop("Install patchwork first.")
    x <- f6_inputs(); rows <- f6_rows()
    human_grid <- f6_grid(x$h, rows)
    mouse_grid <- f6_grid(x$m, rows)
    states <- c("Negative support", "Positive support", "Mixed support",
                "No significant support", "Incomplete")
    vote <- human_grid %>% dplyr::group_by(Model_id, Dataset, Model, Key, Display, Biology) %>%
      dplyr::summarise(N_planned = dplyr::n(), N_available = sum(Available),
        N_negative = sum(Available & Q < FDR & NES < 0, na.rm = TRUE),
        N_positive = sum(Available & Q < FDR & NES > 0, na.rm = TRUE), .groups = "drop") %>%
      dplyr::mutate(State = dplyr::case_when(
        N_available < N_planned ~ "Incomplete",
        N_negative > 0 & N_positive > 0 ~ "Mixed support",
        N_negative > 0 ~ "Negative support", N_positive > 0 ~ "Positive support",
        TRUE ~ "No significant support"))
    counts <- vote %>% dplyr::count(Key, State, name = "Models") %>%
      tidyr::complete(Key = rows$Key, State = states, fill = list(Models = 0L)) %>%
      dplyr::left_join(rows, by = "Key") %>%
      dplyr::mutate(State = factor(State, levels = states))
    stopifnot(all((counts %>% dplyr::group_by(Key) %>%
      dplyr::summarise(N = sum(Models), .groups = "drop"))$N == x$nmodels))
    # Same y scales/row order in both panels; no duplicated heatmap from Fig 3A.
    y_levels <- rev(rows$Display)
    counts$Display <- factor(counts$Display, levels = y_levels)
    mouse_grid$Display <- factor(mouse_grid$Display, levels = y_levels)
    cols <- c("Negative support" = teal, "Positive support" = purple,
      "Mixed support" = "#C99A5D", "No significant support" = "#C7CCD1", "Incomplete" = "#ECEEF0")
    ticks <- unique(round(seq(0, x$nmodels, length.out = min(x$nmodels + 1L, 6L))))
    p1 <- ggplot2::ggplot(counts, ggplot2::aes(Models, Display, fill = State)) +
      ggplot2::geom_col(width = .69, colour = "white", linewidth = .3,
                       position = ggplot2::position_stack(reverse = TRUE)) +
      ggplot2::scale_fill_manual(values = cols, drop = FALSE, name = NULL) +
      ggplot2::scale_x_continuous(breaks = ticks, limits = c(0, x$nmodels), expand = c(0,0)) +
      ggplot2::scale_y_discrete(drop = FALSE, expand = ggplot2::expansion(add = .6)) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1)) +
      f6_theme() + ggplot2::labs(x = "Human models (count)", y = NULL,
        title = "Human | latest treatment vs control") +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 12, face = "bold", colour = species_colors[["Human"]]))
    mx <- max(abs(mouse_grid$NES[mouse_grid$Available]), 1, na.rm = TRUE)
    mouse_grid <- mouse_grid %>% dplyr::mutate(Direction = ifelse(NES < 0, "Negative", "Positive"),
        Star_x = NES + ifelse(NES < 0, -1, 1)*.18*mx,
        Star_h = ifelse(NES < 0, 1, 0),
        Q_for_size = dplyr::if_else(Available, pmax(Q, Q_FLOOR), NA_real_),
        Significance_score = -log10(Q_for_size))
    # Same area-based size transformation as Figure 4A. Original Q unchanged.
    size_upper <- max(-log10(.05), mouse_grid$Significance_score, na.rm = TRUE)
    q_ticks <- sort(unique(c(1, .25, .05, .01, .001, 1e-6, Q_FLOOR)), decreasing = TRUE)
    q_ticks <- q_ticks[q_ticks >= Q_FLOOR & -log10(q_ticks) <= size_upper + 1e-10]
    if (length(q_ticks) > 5L) {
      idx <- unique(c(1L, match(.05, q_ticks), length(q_ticks)))
      remaining <- setdiff(seq_along(q_ticks), idx)
      extra <- min(5L - length(idx), length(remaining))
      if (extra > 0L) idx <- c(idx, remaining[round(seq(1, length(remaining), length.out = extra))])
      q_ticks <- q_ticks[sort(unique(idx))]
    }
    size_labels <- vapply(q_ticks, function(q) {
      if (q < .001) format(q, scientific = TRUE, digits = 1) else format(q, scientific = FALSE, trim = TRUE)
    }, character(1))
    size_labels[q_ticks == Q_FLOOR] <- paste0("<=", size_labels[q_ticks == Q_FLOOR])
    p2 <- ggplot2::ggplot(mouse_grid, ggplot2::aes(NES, Display)) +
      ggplot2::geom_vline(xintercept = 0, colour = "#B4B4B4", linetype = "dashed", linewidth = .5) +
      ggplot2::geom_segment(data = dplyr::filter(mouse_grid, Available),
        ggplot2::aes(x = 0, xend = NES, yend = Display, colour = Direction), linewidth = .8,
        show.legend = FALSE) +
      ggplot2::geom_point(data = dplyr::filter(mouse_grid, Available),
        ggplot2::aes(colour = Direction, size = Significance_score), shape = 16) +
      ggplot2::geom_text(data = dplyr::filter(mouse_grid, SHOW_STARS & Available & Mark != ""),
        ggplot2::aes(x = Star_x, label = Mark, hjust = Star_h), size = 3.2, colour = "#20252A") +
      ggplot2::geom_text(data = dplyr::filter(mouse_grid, !Available),
        ggplot2::aes(x = 0, label = "NA"), colour = "#9CA3AF", size = 3) +
      ggplot2::scale_colour_manual(values = c(Negative = teal, Positive = purple), guide = "none") +
      ggplot2::scale_size_continuous(name = "Mouse q value",
        range = c(POINT_MIN, POINT_MAX), limits = c(0, size_upper),
        breaks = -log10(q_ticks), labels = size_labels) +
      ggplot2::guides(size = ggplot2::guide_legend(order = 2, nrow = 1,
        title.position = "left", override.aes = list(colour = "#4B5563", shape = 16))) +
      ggplot2::scale_x_continuous(limits = c(-1.45*mx, 1.45*mx), breaks = scales::breaks_pretty(n = 5)) +
      ggplot2::scale_y_discrete(drop = FALSE, expand = ggplot2::expansion(add = .6)) +
      f6_theme() + ggplot2::labs(x = "NES (TAK vs vehicle)", y = NULL, title = "Mouse | treatment vs control") +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 12, face = "bold", colour = species_colors[["Mouse"]]))
    caption <- paste0("One vote per human model; any significant latest drug/dose supports a direction; opposite directions = mixed. Missing planned tests = incomplete. ",
      "q < ", FDR, " (", FDR_COLUMN, "). Mouse circle area increases with -log10(q); size capped at q <= ",
      format(Q_FLOOR, scientific = TRUE, digits = 1), ". ",
      if (SHOW_STARS) paste0("Mouse * q < ", FDR, ", ** q < 0.05. ") else "",
      "Not a pooled cross-species test; time and drug exposures differ.")
    p <- patchwork::wrap_plots(p1, p2, widths = c(1.35,1), guides = "collect") +
      patchwork::plot_annotation(caption = if (SHOW_CAPTION) stringr::str_wrap(caption, width = floor(W*13)) else NULL,
        theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 8, hjust = 0)))
    p <- p & ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
    readr::write_csv(human_grid, file.path(out, paste0(ID, "_human_contrast_audit.csv")))
    readr::write_csv(vote, file.path(out, paste0(ID, "_human_model_votes.csv")))
    readr::write_csv(mouse_grid, file.path(out, paste0(ID, "_mouse_NES.csv")))
    readr::write_csv(x$h, file.path(out, paste0(ID, "_latest_inventory.csv")))
    readr::write_csv(tibble::tibble(Q_floor = Q_FLOOR, Score_max = size_upper,
      Point_min_mm = POINT_MIN, Point_max_mm = POINT_MAX),
      file.path(out, paste0(ID, "_mouse_size_scale.csv")))
    f6_save(p, ID, counts, W, H); preview_plot(p)
    invisible(list(plot = p, counts = counts, votes = vote, mouse = mouse_grid, human = human_grid))
  }

  fig6A <- run_fig6A()

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
