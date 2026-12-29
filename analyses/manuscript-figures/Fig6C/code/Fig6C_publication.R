# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig6C"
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
  # Figure 6C | MITRA–ER contrast-level divergence
  # ============================================================

  # Four MITRA NES averaged with equal weight; ER is the original target NES.
  # Difference is descriptive: NES is not a calibrated additive effect size.
  run_fig6C <- function(W = 8.8, H = NULL, ROW_HEIGHT = .28,
    HUMAN_TIME = c("latest", "all"), SHOW_CAPTION = TRUE, ID = "Fig6C_MITRA_ER_divergence") {
    HUMAN_TIME <- match.arg(HUMAN_TIME)
    x <- f6_inputs(require_resistance = TRUE); rows <- f6_rows() %>% dplyr::filter(Biology == "MITRA" | Pathway == er)
    if (nrow(rows) != 5L) stop("Expected four MITRA and one ER pathway.")
    h <- x$h
    if (HUMAN_TIME == "all") h <- meta %>% dplyr::filter(Species == "Human",
      grepl("^Treatment_vs_control", Contrast_type, ignore.case = TRUE)) %>%
      dplyr::arrange(Model, Drug, Time, Comparison)
    cm <- dplyr::bind_rows(dplyr::mutate(h, State = "Human treatment"),
      dplyr::mutate(x$m, State = "Mouse treatment"), dplyr::mutate(x$r, State = "Mouse resistance")) %>%
      dplyr::mutate(Block = ifelse(Species == "Human", paste("Human |", Model), State),
        Display_contrast = paste0(Numerator, " / ", Denominator#, ifelse(Unmatched, " [u]", "")
                                  ),
        Display_contrast = gsub("_", " ", Display_contrast, fixed = TRUE),
        Display_contrast = gsub("Poziotinib", "PZ", Display_contrast, fixed = TRUE))
    a <- f6_grid(cm, rows)
    mitra_keys <- canon(mitra); er_key <- canon(er)
    if (length(mitra_keys) != 4L || !setequal(rows$Key, c(mitra_keys, er_key))) stop("MITRA/ER mismatch with shared helper.")
    z <- a %>% dplyr::select(Comparison, Key, NES) %>% tidyr::pivot_wider(names_from = Key, values_from = NES)
    z$MITRA_mean_NES <- rowMeans(as.matrix(z[, mitra_keys, drop = FALSE]), na.rm = FALSE)
    z$ER_NES <- z[[er_key]]
    z <- cm %>% dplyr::left_join(z, by = "Comparison") %>%
      dplyr::mutate(Complete = is.finite(MITRA_mean_NES) & is.finite(ER_NES),
        Delta_ER_minus_MITRA = ER_NES - MITRA_mean_NES,
        Gap_direction = dplyr::case_when(Delta_ER_minus_MITRA > 0 ~ "ER higher", Delta_ER_minus_MITRA < 0 ~ "MITRA higher", TRUE ~ "Equal"))
    readr::write_csv(a, file.path(out, paste0(ID, "_component_audit.csv")))
    readr::write_csv(z, file.path(out, paste0(ID, "_all_contrast_scores.csv")))
    if (!any(z$Complete)) stop("No complete five-pathway contrasts. See audit.")
    if (any(!z$Complete)) warning("Incomplete contrasts omitted from plot; inspect audit.")
    zz <- dplyr::filter(z, Complete)
    # Key by Comparison (not display label) to preserve distinct doses/time contrasts.
    zz$Block <- factor(zz$Block, levels = unique(cm$Block))
    zz$Row <- factor(zz$Comparison, levels = rev(cm$Comparison))
    labels <- stats::setNames(zz$Display_contrast, zz$Comparison)
    long <- zz %>% tidyr::pivot_longer(c(MITRA_mean_NES, ER_NES), names_to = "Program", values_to = "Value") %>%
      dplyr::mutate(Program = factor(Program, levels = c("MITRA_mean_NES", "ER_NES"), labels = c("MITRA mean NES", "ER UPR NES")))
    if (is.null(H)) H <- max(4.8, 2.2 + ROW_HEIGHT*nrow(zz) + .14*dplyr::n_distinct(zz$Block))
    cap <- paste0("MITRA = equal-weight mean of four pathway NES; ER = ER UPR target NES. ",
      "Segments link programs within the same contrast, not serial samples. Purple = ER NES higher; teal = MITRA NES higher. ",
      "[u] unmatched-time control. Resistance vs TAK is a different reference from treatment vs control. Descriptive comparison; no test of NES differences.")
    p <- ggplot2::ggplot(zz, ggplot2::aes(y = Row)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "#B4B4B4", linewidth = .5) +
      ggplot2::geom_segment(ggplot2::aes(x = MITRA_mean_NES, xend = ER_NES, yend = Row, colour = Gap_direction), linewidth = 1.05, alpha = .85) +
      ggplot2::geom_point(data = long, ggplot2::aes(x = Value, shape = Program), colour = "#303B45", fill = "white", size = 5, stroke = .8) +
      ggplot2::facet_grid(Block ~ ., scales = "free_y", space = "free_y", switch = "y") +
      ggplot2::scale_y_discrete(labels = labels, position = "right", expand = ggplot2::expansion(add = .55)) +
      ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 5), expand = ggplot2::expansion(mult = .12)) +
      ggplot2::scale_shape_manual(values = c("MITRA mean NES" = 21, "ER UPR NES" = 24), name = NULL) +
      ggplot2::scale_colour_manual(values = c("ER higher" = purple, "MITRA higher" = teal, Equal = "#9CA3AF"), guide = "none") +
      f6_theme(axis_text = 12, axis_title = 12, legend = 12, strip = 11) + ggplot2::theme(strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 0, size = 12, face = "bold", margin = ggplot2::margin(3,5,3,5)),
        axis.text.y.left = ggplot2::element_blank(), axis.text.y.right = ggplot2::element_text(hjust = 0, size = 12, margin = ggplot2::margin(l = 5)),
        panel.spacing.y = grid::unit(.13,"cm")) +
      ggplot2::labs(x = "NES (MITRA composite / ER UPR)", y = NULL, caption = if (SHOW_CAPTION) stringr::str_wrap(cap, width = floor(W*13)) else NULL)
    f6_save(p, ID, zz, W, H); preview_plot(p)
    invisible(list(plot = p, scores = z, component_audit = a, plotted = zz))
  }

  fig6C <- run_fig6C(W = 8, H = 6)

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
