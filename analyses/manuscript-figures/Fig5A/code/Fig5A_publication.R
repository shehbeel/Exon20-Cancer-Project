# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig5A"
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
  # FIGURE 5A | Dual-contrast NES scatterplot
  # Standalone extraction from Fig5_publication.R
  # Shared dependencies are sourced automatically.
  # Compact stacked legends; no changes to NES, q or pathway selection.
  # ============================================================

  run_fig5A <- function(
      W = 6, H = 5,
      LEGEND_GAP = 0.05,       # cm between the two guides
      LEGEND_KEY_HEIGHT = 0.40, # cm
      LEGEND_FONT = 9,
      POINT_SIZE = 4,
      LABEL_SIZE = 3.5,
      ID = "Fig5A_dual_contrast_NES"
  ) {
    stopifnot(W > 0, H > 0, LEGEND_GAP >= 0,
              LEGEND_KEY_HEIGHT > 0, LEGEND_FONT > 0,
              POINT_SIZE > 0, LABEL_SIZE > 0)

    # 1. Identify the same mouse model as the original Figure 5.
    rmeta <- dplyr::filter(meta, Species == "Mouse",
                          Numerator == "Resistance", Denominator == "TAK")
    if (nrow(rmeta) != 1L)
      stop("Expected exactly one mouse Resistance vs TAK contrast to identify model.")
    accession <- rmeta$Dataset[[1]]
    model <- rmeta$Model[[1]]

    contrasts <- tibble::tribble(
      ~Arm, ~Numerator, ~Denominator, ~Label,
      "CT", "Combo", "TAK",  "Combo / TAK",
      "CD", "Combo", "TDM1", "Combo / TDM1"
    ) %>%
      dplyr::left_join(
        meta %>%
          dplyr::filter(Species == "Mouse", Dataset == accession, Model == model) %>%
          dplyr::select(Numerator, Denominator, Comparison),
        by = c("Numerator", "Denominator")
      )
    if (nrow(contrasts) != 2L || anyDuplicated(contrasts$Arm) ||
        anyNA(contrasts$Comparison) || anyDuplicated(contrasts$Comparison))
      stop("Expected one unique Combo vs TAK and one unique Combo vs TDM1 comparison.")

    # 2. Preserve all nine original curated pathways and labels.
    rows <- tibble::tribble(
      ~Pathway, ~Display, ~Biology,
      "OXPHOS", "OXPHOS", "MITRA",
      "OXPHOS: MT-Ribosome", "MT-ribosome", "MITRA",
      "Cyto-Ribosome: Biogenesis", "Cyto-ribosome biog.", "MITRA",
      "Cytosolic Protein Import", "Protein import", "MITRA",
      "Metabolism: Glycolysis", "Glycolysis", "Metabolism",
      "Metabolism: TCA Cycle", "TCA cycle", "Metabolism",
      "Metabolism: Fatty Acid Oxidation", "FAO", "Metabolism",
      "Metabolism: Nucleotide Synthesis", "Nucleotide synthesis", "Metabolism",
      "PANoptosis", "PANoptosis", "Cell death"
    ) %>% dplyr::mutate(Key = canon(Pathway))
    stopifnot(!anyDuplicated(rows$Key))

    # 3. Read existing enrichment results. Do not rerun fgsea or DESeq2.
    obs <- d %>%
      dplyr::filter(Species == "Mouse", Dataset == accession, Model == model,
                    Comparison %in% contrasts$Comparison, Key %in% rows$Key) %>%
      dplyr::select(Comparison, Key, NES, Q, Matched_size) %>%
      dplyr::inner_join(dplyr::select(contrasts, Comparison, Arm), by = "Comparison")
    if (anyDuplicated(obs[c("Arm", "Key")]))
      stop("Duplicate pathway results within a direct contrast.")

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
    readr::write_csv(audit, file.path(out, "Fig5A_pathway_coverage.csv"))

    z <- audit %>%
      dplyr::select(Key, Pathway, Display, Biology, Arm, Value, Q, Available) %>%
      tidyr::pivot_wider(names_from = Arm, values_from = c(Value, Q, Available)) %>%
      dplyr::filter(Available_CT, Available_CD) %>%
      dplyr::mutate(
        NES_CT = Value_CT, NES_CD = Value_CD,
        Concordance = dplyr::case_when(
          NES_CT > 0 & NES_CD > 0 ~ "Positive in both",
          NES_CT < 0 & NES_CD < 0 ~ "Negative in both",
          TRUE ~ "Mixed / zero"
        ),
        Support = dplyr::case_when(
          Q_CT < FDR & Q_CD < FDR ~ "Both contrasts",
          Q_CT < FDR | Q_CD < FDR ~ "One contrast",
          TRUE ~ "Neither contrast"
        )
      )
    if (!nrow(z)) stop("No pathways available in both direct contrasts.")
    if (nrow(z) < nrow(rows)) warning("Incomplete pathway pairs omitted; inspect coverage CSV.")

    # 4. Symmetric identical axes, with at most five integer ticks.
    m <- max(abs(c(z$NES_CT, z$NES_CD)), 1) * 1.23
    lim <- c(-m, m)
    # For very wide ranges select symmetric integer increments.
    step <- max(1L, ceiling(m / 2))
    br <- seq(-2 * step, 2 * step, by = step)
    br <- br[br >= lim[1] & br <= lim[2]]
    # Preserve original tick selection for the usual NES range.
    b <- seq.int(ceiling(lim[1]), floor(lim[2]))
    if (length(b) <= 5L) br <- b
    caption <- stringr::str_wrap(paste0(
      "Prespecified pathways; q = ", FDR_COLUMN,
      ". Shape denotes separate adjusted tests, not a joint pathway test. ",
      "Missing pairs omitted and audited. NES concordance is not synergy."
    ), width = floor(W * 12))

    # 5. Original scatterplot, with compact legend rows.
    p <- ggplot2::ggplot(z, ggplot2::aes(NES_CT, NES_CD)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
        colour = "#B4B4B4", linewidth = .55) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
        colour = "#B4B4B4", linewidth = .55) +
      ggplot2::geom_point(ggplot2::aes(fill = Concordance, shape = Support),
        size = POINT_SIZE, stroke = .6, colour = "#303B45") +
      ggrepel::geom_text_repel(ggplot2::aes(label = Display),
        seed = 42, size = LABEL_SIZE, box.padding = .35, point.padding = .3,
        min.segment.length = 0, segment.colour = "#A0A0A0", max.overlaps = Inf,
        xlim = lim, ylim = lim, show.legend = FALSE) +
      ggplot2::scale_fill_manual(
        values = c("Positive in both" = purple, "Negative in both" = teal,
                   "Mixed / zero" = "#9CA3AF"), name = "NES direction",
        breaks = c("Mixed / zero", "Negative in both", "Positive in both")) +
      ggplot2::scale_shape_manual(
        values = c("Both contrasts" = 21, "One contrast" = 24, "Neither contrast" = 22),
        name = paste0("q < ", FDR),
        breaks = c("Both contrasts", "Neither contrast", "One contrast")) +
      ggplot2::scale_x_continuous(breaks = br) +
      ggplot2::scale_y_continuous(breaks = br) +
      ggplot2::coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
      ggplot2::guides(
        fill = ggplot2::guide_legend(order = 1, nrow = 1,
          title.position = "left", override.aes = list(shape = 21)),
        shape = ggplot2::guide_legend(order = 2, nrow = 1,
          title.position = "left", override.aes = list(fill = "#9CA3AF"))) +
      base_theme +
      ggplot2::theme(
        plot.title = ggplot2::element_blank(),
        plot.subtitle = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.background = ggplot2::element_rect(fill = "white", colour = NA),
        panel.border = ggplot2::element_rect(colour = "#B4B4B4", fill = NA, linewidth = .5),
        axis.text = ggplot2::element_text(size = 10, colour = "#20252A"),
        axis.title = ggplot2::element_text(size = 11, face = "plain"),

        # Compact two-line legend: the key requested change.
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box = "vertical",
        legend.box.just = "center",
        legend.spacing.y = grid::unit(LEGEND_GAP, "cm"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.spacing = grid::unit(.12, "cm"),
        legend.key.height = grid::unit(LEGEND_KEY_HEIGHT, "cm"),
        legend.title = ggplot2::element_text(size = LEGEND_FONT),
        legend.text = ggplot2::element_text(size = LEGEND_FONT),

        plot.caption = ggplot2::element_text(size = 8, hjust = 0, lineheight = 1.1,
          margin = ggplot2::margin(t = 4)),
        plot.caption.position = "plot",
        plot.margin = ggplot2::margin(7, 10, 7, 8)
      ) +
      ggplot2::labs(x = "NES (Combo vs TAK)", y = "NES (Combo vs TDM1)",
                    caption = caption)

    # 6. Export vector PDF and original results.
    save_white_pdf(p, ID, W, H, limitsize = FALSE)
    readr::write_csv(z, file.path(out, paste0(ID, "_data.csv")))
    readr::write_csv(contrasts, file.path(out, "Fig5A_comparison_inventory.csv"))
    preview_plot(p)
    invisible(list(plot = p, data = z, coverage = audit, contrasts = contrasts))
  }

  # Generate only Figure 5A.
  fig5A <- run_fig5A()

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
