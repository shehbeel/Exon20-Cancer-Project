# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig1C"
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

  # Figure 1C: publication layout and pathway overview.
  # Uses existing d, meta, canon(), lim, FDR, FDR_COLUMN, MIN_MATCHED,
  # teal, purple, species_colors, out and save_panel(). No statistical changes.

  W <- 13
  H <- 6
  MODEL_GAP <- 0.18
  SPECIES_GAP <- 0.5
  MODULE_GAP <- 0.18

  path_spec <- tibble::tribble(
    ~Pathway, ~Display, ~Biology,
    'Global Translation', 'Global translation', 'Protein',
    'Cyto-Ribosome: Biogenesis', 'Cytosolic ribosome biog.', 'Protein',
    'Cytosolic Protein Import', 'Protein import', 'Protein',
    'OXPHOS', 'OXPHOS', 'OXPHOS',
    'OXPHOS: MT-Ribosome', 'Mitochondrial ribosome', 'OXPHOS',
    'OXPHOS: MT-Biogenesis', 'Mitochondrial biogenesis', 'OXPHOS',
    'Metabolism: Glycolysis', 'Glycolysis', 'Metabolism',
    'Metabolism: TCA Cycle', 'TCA cycle', 'Metabolism',
    'Metabolism: Nucleotide Synthesis', 'Nucleotide synthesis', 'Metabolism',
    'ISR', 'Integrated stress response', 'Stress response',
    'UPR MT/ER: Target-Gene: UPR MT', 'Mitochondrial UPR', 'Stress response',
    'UPR MT/ER: Target-Gene: UPR ER', 'ER UPR', 'Stress response',
    'Mitophagy', 'Mitophagy', 'Stress response',
    'HIF', 'HIF signaling', 'Stress response',
    'Innate Immune', 'Innate immunity', 'Immune',
    'Adaptive Immune', 'Adaptive immunity', 'Immune',
    'mtDNA/dsRNA Innate Immune', 'mtDNA/dsRNA immunity', 'Immune',
    'PANoptosis', 'PANoptosis', 'PANoptosis',
    'Ferroptosis', 'Ferroptosis', 'Iron',
    'RAAS', 'RAAS signaling', 'RAAS'
  ) %>% dplyr::mutate(Key = canon(Pathway))

  # Preserve all 20 selected rows and all original comparisons, even if missing.
  missing_paths <- setdiff(path_spec$Key, d$Key)
  if (length(missing_paths)) warning('Unavailable pathways: ', paste(missing_paths, collapse = '; '))

  row_meta <- path_spec %>%
    dplyr::mutate(
      Gap = dplyr::if_else(
        Biology != dplyr::lag(Biology, default = Biology[1]),
        MODULE_GAP,
        0
      ),
      Y0 = dplyr::row_number() + cumsum(Gap),
      Y = max(Y0) + 1 - Y0
    )

  column_meta <- meta %>%
    dplyr::mutate(
      Species = base::factor(
        Species, levels = c("Human", "Mouse")
      ),
      Short_label = paste0(
        compact_group_pub(Numerator), " / ",
        compact_group_pub(Denominator),
        dplyr::if_else(Unmatched, "\u2020", "")
      )
    ) %>%
    dplyr::group_by(Species, Model) %>%
    dplyr::mutate(
      Short_label = if (anyDuplicated(Short_label)) Label else Short_label,
      Short_label = stringr::str_replace(
        Short_label, " \\*$", "\u2020"
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      Species, Model, Contrast_type, Drug,
      Time, Numerator, Denominator
    ) %>%
    dplyr::mutate(
      Gap = dplyr::case_when(
        Species != dplyr::lag(
          Species, default = dplyr::first(Species)
        ) ~ SPECIES_GAP,
        Model != dplyr::lag(
          Model, default = dplyr::first(Model)
        ) ~ MODEL_GAP,
        TRUE ~ 0
      ),
      X = dplyr::row_number() + cumsum(Gap)
    )

  stopifnot(
    !anyNA(column_meta$Species),
    !anyDuplicated(column_meta$Comparison),
    !anyDuplicated(row_meta$Key)
  )

  # Explicit full grid: unavailable tests remain NA, never replaced with zero.
  observed <- d %>% dplyr::filter(Key %in% row_meta$Key)
  stopifnot(!anyDuplicated(observed[c('Comparison','Key')]))
  z <- tidyr::expand_grid(Comparison = column_meta$Comparison, Key = row_meta$Key) %>%
    dplyr::left_join(observed %>% dplyr::select(Comparison, Key, NES, Q, Mark),
                     by = c('Comparison','Key')) %>%
    dplyr::left_join(column_meta, by = 'Comparison') %>%
    dplyr::left_join(row_meta, by = 'Key')

  # Dynamic NES limits based on plotted pathways
  NES_MIN <- min(z$NES, na.rm = TRUE)
  NES_MAX <- max(z$NES, na.rm = TRUE)

  NES_LIMITS <- c(NES_MIN, NES_MAX)

  # All possible integer breaks within the observed NES range
  NES_INTEGER_BREAKS <- seq(
    from = ceiling(NES_MIN),
    to = floor(NES_MAX),
    by = 1
  )

  # Select up to six approximately evenly spaced integer breaks
  NES_BREAKS <- if (length(NES_INTEGER_BREAKS) >= 6) {
    NES_INTEGER_BREAKS[
      round(seq(
        from = 1,
        to = length(NES_INTEGER_BREAKS),
        length.out = 6
      ))
    ]
  } else {
    NES_INTEGER_BREAKS
  }

  # Determine text contrast from the same Lab-interpolated NES palette.
  # This affects text color only, not enrichment estimates or FDR.
  stopifnot(is.finite(lim), lim > 0)
  # Match text contrast to the actual heatmap color scale
  nes_col <- scales::div_gradient_pal(
    low = teal,
    mid = "white",
    high = purple,
    space = "Lab"
  )

  nes_scaled <- scales::rescale_mid(
    z$NES,
    from = NES_LIMITS,
    mid = 0
  )

  tile_colors <- nes_col(nes_scaled)
  tile_colors[is.na(tile_colors)] <- "#E5E5E5"

  rgb <- grDevices::col2rgb(tile_colors) / 255

  rgb_lin <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )

  lum <- colSums(rgb_lin * c(0.2126, 0.7152, 0.0722))

  z$Mark_color <- ifelse(
    lum < 0.179,
    "white",
    "#20252A"
  )

  xleft <- min(column_meta$X)-0.5
  xright <- max(column_meta$X)+0.5
  ytop <- max(row_meta$Y)+0.5

  MODULE_WIDTH <- 4.8
  PATHWAY_WIDTH <- 7.5
  LABEL_GAP <- 0.3

  module_x <- xleft - MODULE_WIDTH - PATHWAY_WIDTH - LABEL_GAP
  path_x <- module_x + MODULE_WIDTH + LABEL_GAP

  module_headers <- row_meta %>% dplyr::group_by(Biology) %>%
    dplyr::summarise(Ymin = min(Y)-0.48, Ymax = max(Y)+0.48,
                     Ymid = mean(c(Ymin,Ymax)), .groups='drop')
  model_headers <- column_meta %>% dplyr::group_by(Species,Model) %>%
    dplyr::summarise(xmin=min(X)-0.5,xmax=max(X)+0.5,Xmid=mean(c(xmin,xmax)),.groups='drop') %>%
    dplyr::mutate(Model_display = if_else(Model == 'CTG-2534', 'CTG-\n2534', Model))
  species_headers <- column_meta %>% dplyr::group_by(Species) %>%
    dplyr::summarise(xmin=min(X)-0.5,xmax=max(X)+0.5,Xmid=mean(c(xmin,xmax)),.groups='drop') %>%
    dplyr::mutate(Header_color = unname(species_colors[as.character(Species)]))

  p <- ggplot() +
    # Fine white tile separators, no heavy frames.
    geom_tile(data=z, aes(X,Y,fill=NES), width=1,height=1,
              colour='white',linewidth=0.12) +
    geom_text(data=dplyr::filter(z,!is.na(Mark),Mark!=''),
              aes(X,Y,label=Mark,colour=Mark_color),size=2.15,fontface='bold') +
    scale_colour_identity() +
    # Biological module blocks on the left, separated by small white gaps.
    # Biological module blocks
    geom_rect(
      data = module_headers,
      aes(
        xmin = module_x,
        xmax = module_x + MODULE_WIDTH,
        ymin = Ymin,
        ymax = Ymax
      ),
      fill = "#F1F3F5",
      colour = NA
    ) +

    # Biological module labels
    geom_text(
      data = module_headers,
      aes(
        x = module_x + 0.15,
        y = Ymid,
        label = Biology
      ),
      hjust = 0,
      size = 2.5,
      fontface = "bold",
      colour = "#303B45"
    ) +

    # Pathway labels
    geom_text(
      data = row_meta,
      aes(
        x = path_x,
        y = Y,
        label = Display
      ),
      hjust = 0,
      size = 2.65,
      colour = "#20252A"
    ) +
    # Model labels and fine rules instead of heavy gray boxes.
    geom_segment(data=model_headers,aes(x=xmin+0.06,xend=xmax-0.06),
                 y=ytop+0.14,yend=ytop+0.14,colour='#8B949E',linewidth=0.32) +
    geom_text(data=model_headers,aes(x=Xmid,label=Model_display),y=ytop+0.78,
              size=2.75,fontface='bold',lineheight=0.85,colour='#20252A') +
    # Species annotation bars match the colors in Figure 1A.
    geom_segment(data=species_headers,aes(x=xmin,xend=xmax,colour=Header_color),
                 y=ytop+1.48,yend=ytop+1.48,linewidth=1.15) +
    geom_text(data=species_headers,aes(x=Xmid,label=Species),y=ytop+2.08,
              size=3.5,fontface='bold',colour='#20252A') +
    scale_fill_gradient2(
      low = teal,
      mid = "white",
      high = purple,
      midpoint = 0,
      limits = NES_LIMITS,
      breaks = NES_BREAKS,
      labels = scales::label_number(accuracy = 1),
      na.value = "#E5E5E5",
      name = "NES"
    ) +
    scale_x_continuous(breaks=column_meta$X,labels=column_meta$Short_label,
              limits=c(module_x-0.25,xright+0.12),expand=expansion(mult=0)) +
    scale_y_continuous(limits=c(0.5,ytop+2.65),expand=expansion(mult=0)) +
    guides(
      fill = guide_colorbar(
        title.position = "left",
        barwidth = grid::unit(3.8, "cm"),
        barheight = grid::unit(0.42, "cm"),
        ticks = TRUE
      )
    ) +
    base_theme + theme(
      panel.border=element_blank(),panel.grid=element_blank(),
      axis.title=element_blank(),axis.ticks=element_blank(),axis.text.y=element_blank(),
      axis.text.x=element_text(size=7.4,angle=45,hjust=1,vjust=1,colour='#20252A',
                               margin=margin(t=3)),
      plot.title=element_blank(),plot.subtitle=element_blank(),
      legend.position='bottom',legend.title=element_text(size=9,face='bold'),
      legend.text=element_text(size=8),legend.margin=margin(0,0,0,0),
      plot.caption=element_text(size=8,hjust=0,lineheight=1.1,margin=margin(t=5)),
      plot.caption.position='plot',plot.margin=margin(6,7,5,7)
    ) + labs(x=NULL,y=NULL,title=NULL,caption=paste0(
      '* q < ',FDR,'; ** q < 0.05 (',FDR_COLUMN,');  \u2020 unmatched control time;  gray = unavailable.'))

  save_panel(p,'Fig1C_publication_NES',z,w=W,h=H)
  readr::write_csv(column_meta,file.path(out,'Fig1C_publication_comparison_labels.csv'))
  readr::write_csv(row_meta,file.path(out,'Fig1C_publication_pathway_labels.csv'))
  # Suggested manuscript legend (not embedded in panel): B4142, BI-4142;
  # B1622, BI-1622; PZ, poziotinib; Res, resistance; Veh, vehicle; Nat, Natrosol.
  # Numerator / denominator labels specify contrast direction. Doses are in the
  # comparison key. Minimum matched genes = MIN_MATCHED from helper script.

  # Record package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
