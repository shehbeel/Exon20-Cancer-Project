# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig4B"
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
  # FIGURE 4B | Compartment-specific stress remodeling
  # Shared-coordinate layout modeled on Figure 2B.
  # Shared dependencies are loaded automatically by the panel entry point.
  # No new differential expression or fgsea tests are performed.
  # ============================================================

  run_fig4B <- function(
      W = 5.5, H = 4,
      BLOCK_GAP = 0.55, MODULE_GAP = 0.18,
      MODULE_WIDTH = 2.6, PATHWAY_WIDTH = 4.0,
      LABEL_GAP = 0.10,
      MODULE_FONT = 2.9, PATHWAY_FONT = 2.9,
      X_FONT = 8, STAR_FONT = 2.7,
      SHOW_STARS = TRUE,
      ID = "Fig4B_compartment_stress"
  ) {
    stopifnot(W > 0, H > 0, BLOCK_GAP >= 0, MODULE_GAP >= 0,
              MODULE_WIDTH > 0, PATHWAY_WIDTH > 0, LABEL_GAP >= 0)
    wr <- function(x, suffix) {
      readr::write_csv(x, file.path(out, paste0(ID, "_", suffix, ".csv")))
    }

    # 1. Preserve the seven original biologically specified rows.
    rows <- tibble::tribble(
      ~Pathway, ~Display, ~Biology,
      "ISR", "ISR", "Integrated\nstress",
      "ISR: Target-Gene", "ISR target genes", "Integrated\nstress",
      "UPR MT/ER: Sensor/Initiator: UPR MT", "Mitochondrial UPR sensors", "Mitochondrial\nproteostasis",
      "UPR MT/ER: Target-Gene: UPR MT", "Mitochondrial UPR targets", "Mitochondrial\nproteostasis",
      "Mitophagy", "Mitophagy", "Mitochondrial\nproteostasis",
      "UPR MT/ER: Sensor/Initiator: UPR ER", "ER UPR sensors", "ER\nproteostasis",
      "UPR MT/ER: Target-Gene: UPR ER", "ER UPR targets", "ER\nproteostasis"
    ) %>%
      dplyr::mutate(
        Row = canon(Pathway),
        Gap = dplyr::if_else(Biology != dplyr::lag(Biology, default = dplyr::first(Biology)), MODULE_GAP, 0),
        Y0 = dplyr::row_number() + cumsum(Gap),
        Y = max(Y0) + 1 - Y0
      )
    stopifnot(!anyDuplicated(rows$Row))

    # 2. Identify the exact resistance model and dataset.
    rmeta <- meta %>%
      dplyr::filter(Species == "Mouse", Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L) stop("Expected one mouse Resistance vs TAK comparison; inspect meta.")
    accession <- rmeta$Dataset[[1]]
    model <- rmeta$Model[[1]]
    md <- meta %>%
      dplyr::filter(Species == "Mouse", Dataset == accession, Model == model)

    # 3. Retain all seven planned contrasts, even if unavailable.
    contrast_meta <- tibble::tribble(
      ~Numerator, ~Denominator, ~Contrast_label, ~Block,
      "TAK", "Vehicle", "TAK / Veh", "Versus vehicle",
      "TDM1", "Vehicle", "TDM1 / Veh", "Versus vehicle",
      "Combo", "Vehicle", "Combo / Veh", "Versus vehicle",
      "Resistance", "Vehicle", "Res / Veh", "Versus vehicle",
      "Combo", "TAK", "Combo / TAK", "Direct contrasts",
      "Combo", "TDM1", "Combo / TDM1", "Direct contrasts",
      "Resistance", "TAK", "Res / TAK", "Direct contrasts"
    ) %>%
      dplyr::mutate(Ord = dplyr::row_number()) %>%
      dplyr::left_join(md, by = c("Numerator", "Denominator")) %>%
      dplyr::mutate(
        X = Ord + cumsum(dplyr::if_else(Block != dplyr::lag(Block, default = dplyr::first(Block)), BLOCK_GAP, 0)),
        Contrast_id = dplyr::if_else(is.na(Comparison), paste0("unavailable_", Ord), as.character(Comparison))
      )
    stopifnot(nrow(contrast_meta) == 7L,
              !anyDuplicated(contrast_meta$Ord), !anyDuplicated(contrast_meta$Contrast_id))
    if (anyNA(contrast_meta$Comparison)) warning("Unavailable planned contrasts retained as gray columns.")
    wr(contrast_meta, "comparison_labels")
    wr(rows, "row_labels")

    # 4. Extract existing pathway statistics. Use only required columns
    #    so metadata and curated biological labels cannot collide.
    observed <- d %>%
      dplyr::filter(Species == "Mouse", Dataset == accession, Model == model,
                    Key %in% rows$Row,
                    Comparison %in% stats::na.omit(contrast_meta$Comparison)) %>%
      dplyr::transmute(Contrast_id = as.character(Comparison), Row = Key,
                       NES, Q, Matched_size)
    stopifnot(!anyDuplicated(observed[c("Contrast_id", "Row")]))

    z <- tidyr::expand_grid(Contrast_id = contrast_meta$Contrast_id, Row = rows$Row) %>%
      dplyr::left_join(observed, by = c("Contrast_id", "Row")) %>%
      dplyr::left_join(contrast_meta, by = "Contrast_id") %>%
      dplyr::left_join(rows, by = "Row") %>%
      dplyr::mutate(
        Available = is.finite(NES) & is.finite(Q) & Q >= 0 & Q <= 1,
        Value = dplyr::if_else(Available, NES, NA_real_),
        Mark = dplyr::case_when(Available & Q < .05 ~ "**", Available & Q < FDR ~ "*", TRUE ~ "")
      )
    stopifnot(nrow(z) == 49L)
    wr(dplyr::select(z, Contrast_id, Contrast_label, Pathway, Display, Biology, NES, Q, Matched_size, Available), "pathway_coverage")
    if (!any(z$Available)) stop("No eligible NES results; inspect pathway coverage CSV.")
    if (any(!z$Available)) message(sum(!z$Available), " of 49 planned tiles are unavailable (gray).")

    # 5. Dynamic observed NES limits. Maximum five integer legend ticks;
    #    white remains at zero, as in Figure 1C / Figure 2B.
    NES_LIMITS <- range(z$Value, na.rm = TRUE)
    if (diff(NES_LIMITS) == 0) {
      warning("All available NES values are identical; minimally expanding color limits.")
      NES_LIMITS <- NES_LIMITS + c(-.01, .01)
    }
    lo <- ceiling(NES_LIMITS[1]); hi <- floor(NES_LIMITS[2])
    ints <- if (lo <= hi) seq.int(lo, hi) else numeric()
    NES_BREAKS <- if (length(ints) > 5L) ints[round(seq(1, length(ints), length.out = 5))] else ints
    if (0 %in% ints && !0 %in% NES_BREAKS && length(NES_BREAKS) > 2L) {
      k <- seq.int(2L, length(NES_BREAKS) - 1L)
      NES_BREAKS[k[which.min(abs(NES_BREAKS[k]))]] <- 0
    }
    NES_BREAKS <- sort(unique(NES_BREAKS))
    # If the range contains no integers, use actual endpoints rather than
    # an unlabeled legend or rounding both endpoints to the same integer.
    if (!length(NES_BREAKS)) NES_BREAKS <- NES_LIMITS
    legend_accuracy <- if (all(NES_BREAKS == round(NES_BREAKS))) 1 else .001

    # Contrast-aware significance marks, using the identical tile palette.
    pal <- scales::div_gradient_pal(low = teal, mid = "white", high = purple, space = "Lab")
    cols <- pal(scales::rescale_mid(z$Value, from = NES_LIMITS, mid = 0))
    cols[is.na(cols)] <- "#E5E5E5"
    rgb <- grDevices::col2rgb(cols) / 255
    rgb <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
    z$Mark_color <- ifelse(colSums(rgb * c(.2126, .7152, .0722)) < .179, "white", "#20252A")

    # 6. Figure 2B-style shared-coordinate annotation positions.
    # Keep unit-width tiles and unit-spaced columns. Adjust W to compress
    # the entire horizontal layout, including module and pathway columns.
    # All three components share the same x coordinate scale.
    xleft <- min(contrast_meta$X) - .5
    xright <- max(contrast_meta$X) + .5
    ytop <- max(rows$Y) + .5
    path_x <- xleft - PATHWAY_WIDTH
    module_x <- path_x - LABEL_GAP - MODULE_WIDTH
    module_headers <- rows %>%
      dplyr::group_by(Biology) %>%
      dplyr::summarise(ymin = min(Y) - .48, ymax = max(Y) + .48,
                       Ymid = mean(c(ymin, ymax)), .groups = "drop")
    block_headers <- contrast_meta %>%
      dplyr::group_by(Block) %>%
      dplyr::summarise(xmin = min(X) - .5, xmax = max(X) + .5,
                       Xmid = mean(c(xmin, xmax)), .groups = "drop")

    caption <- paste0(if (SHOW_STARS) paste0("* q < ", FDR, "; ** q < 0.05 (", FDR_COLUMN, "); ") else "",
                      "Minimum matched genes = ", MIN_MATCHED,
                      ". Gray = unavailable. Numerator / denominator defines contrast direction.")

    # 7. Publication-ready heatmap.
    p <- ggplot2::ggplot() +
      ggplot2::geom_tile(data = z, ggplot2::aes(X, Y, fill = Value),
                         width = 1, height = 1, colour = "white", linewidth = .18)
    if (SHOW_STARS) {
      p <- p + ggplot2::geom_text(data = dplyr::filter(z, Available, Mark != ""),
                                  ggplot2::aes(X, Y, label = Mark, colour = Mark_color), size = STAR_FONT, fontface = "bold") +
        ggplot2::scale_colour_identity()
    }
    p <- p +
      ggplot2::geom_rect(data = module_headers,
                         ggplot2::aes(xmin = module_x, xmax = module_x + MODULE_WIDTH, ymin = ymin, ymax = ymax),
                         fill = "#F1F3F5", colour = NA) +
      ggplot2::geom_text(data = module_headers,
                         ggplot2::aes(x = module_x + .12, y = Ymid, label = Biology),
                         hjust = 0, size = MODULE_FONT, fontface = "bold", lineheight = .9, colour = "#303B45") +
      ggplot2::geom_text(data = rows, ggplot2::aes(x = path_x, y = Y, label = Display),
                         hjust = 0, size = PATHWAY_FONT, colour = "#20252A") +
      ggplot2::geom_segment(data = block_headers,
                            ggplot2::aes(x = xmin + .04, xend = xmax - .04),
                            y = ytop + .14, yend = ytop + .14, colour = "#8B949E", linewidth = .4) +
      ggplot2::geom_text(data = block_headers, ggplot2::aes(x = Xmid, label = Block),
                         y = ytop + .6, size = 3, fontface = "bold", colour = "#20252A") +
      ggplot2::annotate("segment", x = xleft, xend = xright,
                        y = ytop + 1.1, yend = ytop + 1.1, colour = unname(species_colors["Mouse"]), linewidth = 1.1) +
      ggplot2::annotate("text", x = mean(c(xleft, xright)), y = ytop + 1.6,
                        label = paste("Mouse |", model), size = 3.2, fontface = "bold", colour = "#20252A") +
      ggplot2::scale_fill_gradient2(low = teal, mid = "white", high = purple,
                                    midpoint = 0, limits = NES_LIMITS, breaks = NES_BREAKS,
                                    labels = scales::label_number(accuracy = legend_accuracy), na.value = "#E5E5E5", name = "NES") +
      ggplot2::scale_x_continuous(breaks = contrast_meta$X, labels = contrast_meta$Contrast_label,
                                  limits = c(module_x - .15, xright + .1), expand = ggplot2::expansion(mult = 0)) +
      ggplot2::scale_y_continuous(breaks = NULL, limits = c(.5, ytop + 2.1), expand = ggplot2::expansion(mult = 0)) +
      ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "left",
                                                     barwidth = grid::unit(3.8, "cm"), barheight = grid::unit(.4, "cm"), ticks = TRUE)) +
      base_theme + ggplot2::theme(
        plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        axis.title = ggplot2::element_blank(), axis.line = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(size = X_FONT, angle = 45, hjust = 1, vjust = 1,
                                            colour = "#20252A", margin = ggplot2::margin(t = 3)),
        legend.position = "bottom", legend.title = ggplot2::element_text(size = 9, face = "bold"),
        legend.text = ggplot2::element_text(size = 8), legend.margin = ggplot2::margin(0,0,0,0),
        plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.1, margin = ggplot2::margin(t = 5)),
        plot.caption.position = "plot", plot.margin = ggplot2::margin(7,10,8,8)
      ) + ggplot2::labs(x = NULL, y = NULL, title = NULL,
                        caption = stringr::str_wrap(caption, width = floor(W * 12)))

    # 8. Export vector PDF and all plotting data.
    save_pdf(file.path(plot_dir, paste0(ID, ".pdf")), p, device = "pdf",
                    width = W, height = H, units = "in", bg = "white", limitsize = FALSE)
    wr(z, "data")
    wr(tibble::tibble(Min = NES_LIMITS[1], Max = NES_LIMITS[2], Breaks = paste(NES_BREAKS, collapse = "; ")), "scale")
    preview_plot(p)
    invisible(list(plot = p, data = z, comparison_labels = contrast_meta,
                   row_labels = rows, NES_limits = NES_LIMITS, NES_breaks = NES_BREAKS))
  }

  # Automatically generate Figure 4B when sourced.
  fig4B <- run_fig4B(
    W = 5.5, H = 4,
    BLOCK_GAP = 0.3, MODULE_GAP = 0.18,
    MODULE_WIDTH = 2.6, PATHWAY_WIDTH = 4.0,
    LABEL_GAP = 0.10,
    MODULE_FONT = 3, PATHWAY_FONT = 2.9,
    X_FONT = 8, STAR_FONT = 3.3
  )

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
