# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig5B"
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
  # FIGURE 5B | Immune and tissue-remodeling programs
  # Standalone extraction from Fig5_publication.R.
  # Shared dependencies are sourced automatically.
  # Existing mouse fgsea results only; no new enrichment tests.
  # ============================================================

  run_fig5B <- function(
      W = 8.8, H = 6.2,
      BLOCK_GAP = 0.32, MODULE_GAP = 0.16, # cm
      MODULE_FONT = 9, PATHWAY_FONT = 10,
      BLOCK_FONT = 10, X_FONT = 9, STAR_FONT = 3,
      LEGEND_WIDTH = 3.8, LEGEND_HEIGHT = 0.40, # cm
      SHOW_STARS = TRUE, SHOW_CAPTION = TRUE,
      ID = "Fig5B_immune_tissue_NES"
  ) {
    stopifnot(W > 0, H > 0, BLOCK_GAP >= 0, MODULE_GAP >= 0,
              all(c(MODULE_FONT, PATHWAY_FONT, BLOCK_FONT, X_FONT,
                    STAR_FONT, LEGEND_WIDTH, LEGEND_HEIGHT) > 0))
    wr <- function(x, suffix) {
      readr::write_csv(x, file.path(out, paste0(ID, "_", suffix, ".csv")))
    }

    # 1. Select the exact mouse dataset/model used in Figure 4.
    rmeta <- meta %>% dplyr::filter(Species == "Mouse",
                                    Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L) stop("Expected one mouse Resistance vs TAK comparison; inspect meta.")
    accession <- rmeta$Dataset[[1]]
    model <- rmeta$Model[[1]]
    md <- meta %>% dplyr::filter(Species == "Mouse", Dataset == accession, Model == model)

    # 2. Keep all five planned contrasts, including missing columns.
    contrasts <- tibble::tribble(
      ~Arm, ~Numerator, ~Denominator, ~Label, ~Block,
      "TV", "TAK", "Vehicle", "TAK / Veh", "Vs. vehicle",
      "DV", "TDM1", "Vehicle", "TDM1 / Veh", "Vs. vehicle",
      "CV", "Combo", "Vehicle", "Combo / Veh", "Vs. vehicle",
      "CT", "Combo", "TAK", "Combo / TAK", "Vs. single\nagents",
      "CD", "Combo", "TDM1", "Combo / TDM1", "Vs. single\nagents"
    ) %>% dplyr::left_join(dplyr::select(md, Numerator, Denominator, Comparison),
                           by = c("Numerator", "Denominator"))
    stopifnot(nrow(contrasts) == 5L, !anyDuplicated(contrasts$Arm),
              !anyDuplicated(stats::na.omit(contrasts$Comparison)))
    if (anyNA(contrasts$Comparison)) warning("Missing planned comparisons retained as gray columns.")
    contrasts$Dataset <- accession
    contrasts$Model <- model
    wr(contrasts, "comparison_inventory")

    # 3. Original 14 pathway rows, in original biological order.
    rows <- tibble::tribble(
        ~Pathway, ~Display, ~Biology,
        "mtDNA/dsRNA Innate Immune: Release mtDNA/dsRNA", "Nucleic-acid release", "Mitochondrial\nnucleic-acid sensing",
        "mtDNA/dsRNA Innate Immune: cGAS-STING", "cGAS-STING", "Mitochondrial\nnucleic-acid sensing",
        "mtDNA/dsRNA Innate Immune: ZBP1", "ZBP1", "Mitochondrial\nnucleic-acid sensing",
        "mtDNA/dsRNA Innate Immune: Inflammasome", "Inflammasome", "Mitochondrial\nnucleic-acid sensing",
        "mtDNA/dsRNA Innate Immune: MAVS singlesome", "MAVS signaling", "Mitochondrial\nnucleic-acid sensing",
        "Innate Immune: Inflammation", "Innate inflammation", "Immune\nresponse",
        "Innate Immune: Antigen Presentation", "Innate antigen presentation", "Immune\nresponse",
        "Adaptive Immune: Antigen Presentation", "Adaptive antigen presentation", "Immune\nresponse",
        "Adaptive Immune: Cytokines", "Adaptive cytokines", "Immune\nresponse",
        "Extracellular Matrix", "Extracellular matrix", "Tissue\nremodeling",
        "Senescence", "Senescence", "Tissue\nremodeling",
        "RAAS: Tissue Damage: Complement Activation / Fibrin Deposition", "Complement / fibrin deposition", "Tissue\nremodeling",
        "RAAS: Vascular Inflammation: Hyaluronan Accumulation", "Hyaluronan accumulation", "Tissue\nremodeling",
        "RAAS: Vascular Inflammation: Bradykinin Production", "Bradykinin production", "Tissue\nremodeling") %>% dplyr::mutate(Key = canon(Pathway), Row = Key)
    stopifnot(nrow(rows) == 14L, !anyDuplicated(rows$Key))
    wr(rows, "row_labels")

    # 4. Join only required statistics, avoiding overlapping label columns.
    obs <- d %>%
      dplyr::filter(Species == "Mouse", Dataset == accession, Model == model,
                    Comparison %in% stats::na.omit(contrasts$Comparison), Key %in% rows$Key) %>%
      dplyr::select(Comparison, Key, NES, Q, Matched_size) %>%
      dplyr::inner_join(dplyr::select(contrasts, Comparison, Arm), by = "Comparison")
    stopifnot(!anyDuplicated(obs[c("Arm", "Key")]))

    audit <- tidyr::expand_grid(Arm = contrasts$Arm, Key = rows$Key) %>%
      dplyr::left_join(dplyr::select(obs, -Comparison), by = c("Arm", "Key")) %>%
      dplyr::left_join(rows, by = "Key") %>%
      dplyr::left_join(contrasts, by = "Arm") %>%
      dplyr::mutate(
        Available = is.finite(NES) & is.finite(Q) & Q >= 0 & Q <= 1,
        Value = dplyr::if_else(Available, NES, NA_real_),
        Mark = dplyr::case_when(Available & Q < .05 ~ "**",
                                Available & Q < FDR ~ "*", TRUE ~ "")
      )
    stopifnot(nrow(audit) == 70L)
    wr(audit, "pathway_coverage")
    if (!any(audit$Available)) stop("No eligible NES results; inspect pathway coverage CSV.")
    message(sum(audit$Available), " / 70 eligible tiles; unavailable tiles are gray.")

    # 5. Observed NES range; zero-centered diverging palette.
    # At most five integer legend labels, or actual endpoints if no integers.
    lim <- range(audit$Value, na.rm = TRUE)
    scale_info <- figure_observed_scale(lim)
    lim <- scale_info$limits
    br <- scale_info$breaks
    fmt <- scale_info$formatter

    # Calculate asterisk contrast from the same palette as ggplot2.
    pal <- scales::div_gradient_pal(low = teal, mid = "white", high = purple, space = "Lab")
    cols <- pal(scales::rescale_mid(audit$Value, from = lim, mid = 0))
    cols[is.na(cols)] <- "#E5E5E5"
    rgb <- grDevices::col2rgb(cols) / 255
    rgb <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)

    z <- audit %>% dplyr::mutate(
      Mark_color = ifelse(colSums(rgb * c(.2126, .7152, .0722)) < .179, "white", "#20252A"),
      Row = factor(Row, levels = rev(rows$Row)),
      Biology = factor(Biology, levels = unique(rows$Biology)),
      Arm = factor(Arm, levels = contrasts$Arm),
      Block = factor(Block, levels = unique(contrasts$Block))
    )

    # 6. Heatmap. Native facets keep modules left and pathway labels right.
    p <- ggplot2::ggplot(z, ggplot2::aes(Arm, Row)) +
      ggplot2::geom_tile(ggplot2::aes(fill = Value), colour = "white", linewidth = .18)
    if (SHOW_STARS) {
      p <- p + ggplot2::geom_text(
        data = dplyr::filter(z, Mark != ""),
        ggplot2::aes(label = Mark, colour = Mark_color),
        size = STAR_FONT, fontface = "bold") + ggplot2::scale_colour_identity()
    }

    caption <- if (SHOW_CAPTION) stringr::str_wrap(paste0(
      if (SHOW_STARS) paste0("* q < ", FDR, "; ** q < 0.05 (", FDR_COLUMN, "). ") else "",
      "Gray = unavailable; minimum matched genes = ", MIN_MATCHED,
      ". Bulk transcriptional signatures do not demonstrate nucleic-acid release, immune activation or cell abundance."),
      width = floor(W * 12)) else NULL

    p <- p +
      ggplot2::facet_grid(Biology ~ Block, scales = "free", space = "free", switch = "y") +
      ggplot2::scale_x_discrete(labels = stats::setNames(contrasts$Label, contrasts$Arm),
                               expand = ggplot2::expansion(add = 0)) +
      ggplot2::scale_y_discrete(labels = stats::setNames(rows$Display, rows$Row), position = "right",
                               expand = ggplot2::expansion(add = 0)) +
      ggplot2::scale_fill_gradient2(low = teal, mid = "white", high = purple,
                                    midpoint = 0, limits = lim, breaks = br,
                                    labels = fmt, na.value = "#E5E5E5", name = "NES") +
      ggplot2::guides(fill = ggplot2::guide_colorbar(title.position = "left",
        barwidth = grid::unit(LEGEND_WIDTH, "cm"), barheight = grid::unit(LEGEND_HEIGHT, "cm"))) +
      base_theme + ggplot2::theme(
        plot.title = ggplot2::element_blank(), plot.subtitle = ggplot2::element_blank(),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
        axis.title = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
        axis.line = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = X_FONT, colour = "#20252A"),
        axis.text.y.left = ggplot2::element_blank(),
        axis.text.y.right = ggplot2::element_text(hjust = 0, size = PATHWAY_FONT,
          colour = "#20252A", margin = ggplot2::margin(l = 5)),
        strip.placement = "outside",
        strip.background = ggplot2::element_rect(fill = "#F1F3F5", colour = NA),
        strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", size = MODULE_FONT,
          colour = "#303B45", lineheight = .95, margin = ggplot2::margin(5, 7, 5, 7)),
        strip.text.x = ggplot2::element_text(face = "bold", size = BLOCK_FONT, colour = "#303B45",
          margin = ggplot2::margin(5, 4, 5, 4)),
        panel.spacing.x = grid::unit(BLOCK_GAP, "cm"), panel.spacing.y = grid::unit(MODULE_GAP, "cm"),
        legend.position = "bottom", legend.title = ggplot2::element_text(size = 9),
        legend.text = ggplot2::element_text(size = 9),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(.12, "cm"),
        plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.1),
        plot.caption.position = "plot", plot.margin = ggplot2::margin(7, 10, 7, 8)
      ) + ggplot2::labs(x = NULL, y = NULL, caption = caption)

    # 7. Export vector PDF, 600-dpi PNG, data and color-scale audit.
    save_white_pdf(p, ID, W, H, limitsize = FALSE)
    wr(z, "data")
    wr(tibble::tibble(Min = lim[1], Max = lim[2], Breaks = paste(br, collapse = ";"),
                      Q_column = FDR_COLUMN, FDR = FDR, Minimum_matched = MIN_MATCHED), "scale")
    preview_plot(p)
    invisible(list(plot = p, data = z, coverage = audit, contrasts = contrasts,
                   rows = rows, limits = lim, breaks = br))
  }

  # Generate Figure 5B only.
  fig5B <- run_fig5B(
    W = 6, H = 6.2,
    BLOCK_GAP = 0.32, MODULE_GAP = 0.16, # cm
    MODULE_FONT = 10, PATHWAY_FONT = 11,
    BLOCK_FONT = 10, X_FONT = 11, STAR_FONT = 3
  )

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
