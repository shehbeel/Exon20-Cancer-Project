# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig5D"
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

  # Figure 5D | Relative immune composition, GSE188446
  # Plot-only replacement: reads the original seq-ImmuCC LLSR estimates.
  # Does not rerun deconvolution, renormalize fractions or perform inference.
  # Shared I/O only; no enrichment data or DESeq2 objects required.

  run_fig5D_plot <- function(
      ROOT = root_dir,
      FRACTIONS_FILE = NULL,
      MAIN_CELLS = c('Macrophages','Neutrophils','Eosinophils',
                     'CD8 T Cells','CD4 T Cells','B Cells'),
      W = 8.1, H = 4.5, NCOL = 3L,
      Y_MAX = NULL, SHOW_N = TRUE, MAKE_SUPPLEMENT = TRUE,
      SHOW_CAPTION = TRUE, POINT_SIZE = 2.6, SEED = 42L,
      ID = 'Fig5D_cell_fractions_refined') {

    pkgs <- c('ggplot2','dplyr','readr','tidyr','scales','tibble')
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
    if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
    ROOT <- normalizePath(ROOT,mustWork=TRUE)
    if(is.null(FRACTIONS_FILE)) FRACTIONS_FILE <- file.path(ROOT,'data','validation','mouse_cell_fractions.csv')
    if(!file.exists(FRACTIONS_FILE)) stop('Missing file: ',FRACTIONS_FILE,'; run Fig5D_mouse_deconvolution.R first.')
    # Honor ROOT overrides for both the input and panel-specific output paths.
    panel_path <- file.path(ROOT, 'analyses', 'manuscript-figures', 'Fig5D')
    out <- file.path(panel_path, 'results')
    plot_dir <- file.path(panel_path, 'plots')
    for (directory in c(out, plot_dir)) {
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    }
    groups <- c('Vehicle','TAK','TDM1','Combo')
    cols <- c(Vehicle='#9CA3AF',TAK='#315A94',TDM1='#CB9867',Combo='#39856B')
    all_cells <- c('Macrophages','Monocytes','Neutrophils','Dendritic Cells',
                   'CD8 T Cells','CD4 T Cells','NK Cells','B Cells','Eosinophils','Mast Cells')
    key <- function(x) tolower(gsub('[^A-Za-z0-9]','',trimws(as.character(x))))
    lookup <- setNames(all_cells,key(all_cells))
    display <- c('Macrophages'='Macrophages','Monocytes'='Monocytes',
        'Neutrophils'='Neutrophils','Dendritic Cells'='Dendritic cells',
        'CD8 T Cells'='CD8 T cells','CD4 T Cells'='CD4 T cells',
        'NK Cells'='NK cells','B Cells'='B cells','Eosinophils'='Eosinophils',
        'Mast Cells'='Mast cells')
    z <- readr::read_csv(FRACTIONS_FILE,show_col_types=FALSE,
        col_types=readr::cols(Sample_id=readr::col_character(),Group=readr::col_character(),
                             Cell_type=readr::col_character(),Fraction=readr::col_double()))
    required <- c('Sample_id','Group','Cell_type','Fraction')
    if(!all(required %in% names(z))) stop('Required columns: ',paste(required,collapse=', '))
    z <- dplyr::filter(z,Group %in% groups)
    if(!nrow(z) || !all(groups %in% z$Group)) stop('Expected all four treatment arms.')
    if(anyNA(z$Sample_id) || any(!nzchar(trimws(z$Sample_id)))) stop('Missing sample IDs.')
    if('Dataset' %in% names(z) && (anyNA(z$Dataset) || any(z$Dataset!='GSE188446'))) stop('Unexpected dataset.')
    if('Model' %in% names(z) && dplyr::n_distinct(z$Model)!=1L) stop('Expected one mouse tumor model.')
    if('Method' %in% names(z) && (anyNA(z$Method) || any(!grepl('seq.?ImmuCC',z$Method,ignore.case=TRUE)))) stop('Expected seq-ImmuCC fractions.')
    z$Cell_type <- unname(lookup[key(z$Cell_type)])
    if(anyNA(z$Cell_type)) stop('Unrecognized cell labels; inspect original CSV.')
    if(any(!is.finite(z$Fraction) | z$Fraction<0 | z$Fraction>1)) stop('Expected finite fractions in [0,1].')
    if(anyDuplicated(z[c('Sample_id','Cell_type')])) stop('Duplicate sample/cell pairs.')
    sample_group <- dplyr::distinct(z,Sample_id,Group)
    if(anyDuplicated(sample_group$Sample_id)) stop('A sample occurs in multiple groups.')
    qc <- dplyr::summarise(dplyr::group_by(z,Sample_id),
         N_populations=dplyr::n_distinct(Cell_type),Fraction_sum=sum(Fraction),.groups='drop')
    if(any(qc$N_populations!=10L | abs(qc$Fraction_sum-1)>1e-4)) {
      stop('Expected all ten original populations summing to 1 per sample. Do not use a subset or renormalize.')
    }
    MAIN_CELLS <- unname(lookup[key(MAIN_CELLS)])
    if(!length(MAIN_CELLS) || anyNA(MAIN_CELLS) || anyDuplicated(MAIN_CELLS)) stop('Invalid MAIN_CELLS.')
    stopifnot(length(NCOL)==1L,NCOL>=1, W>0,H>0,POINT_SIZE>0)
    z$Group <- factor(z$Group,levels=groups)
    n_group <- dplyr::count(sample_group,Group,name='N_tumors')
    xlab <- setNames(groups,groups)
    if(SHOW_N) xlab[n_group$Group] <- paste0(n_group$Group,'\n(n=',n_group$N_tumors,')')

    # Group summaries for ALL 10 cell populations, without hypothesis tests.
    summary <- dplyr::summarise(dplyr::group_by(z,Cell_type,Group),
        N_tumors=dplyr::n(),Mean=mean(Fraction),Median=stats::median(Fraction),
        SD=stats::sd(Fraction),Min=min(Fraction),Max=max(Fraction),.groups='drop')
    summary$Mean_percent <- 100*summary$Mean
    wide <- tidyr::pivot_wider(dplyr::select(summary,Cell_type,Group,Mean_percent),
                             names_from=Group,values_from=Mean_percent)
    wide <- dplyr::mutate(wide,Combo_minus_Vehicle_pp=Combo-Vehicle,
        Combo_minus_TAK_pp=Combo-TAK,Combo_minus_TDM1_pp=Combo-TDM1)
    wide$In_main_figure <- wide$Cell_type %in% MAIN_CELLS

    # Shared scale across main AND supplementary panels. No population-specific scaling.
    # 10-percentage-point ticks (or 5 pp for small estimates), zero baseline.
    if(is.null(Y_MAX)) {
      step <- if(max(z$Fraction)>.25) .10 else .05
      Y_MAX <- min(1,max(step,ceiling((max(z$Fraction)+.015)/step)*step))
    }
    if(length(Y_MAX)!=1L || !is.finite(Y_MAX) || Y_MAX<max(z$Fraction) || Y_MAX>1 || Y_MAX<=0)
      stop('Y_MAX must include every original estimate and be <= 1.')
    y_breaks <- pretty(c(0,Y_MAX),n=4)
    y_breaks <- y_breaks[y_breaks>=0 & y_breaks<=Y_MAX+1e-9]

    # Keep individual biological tumor samples; line = arithmetic tumor-group mean.
    # No SEM/p-values because animal independence has not been verified.
    caption <- paste0('seq-ImmuCC (LLSR); fractions relative to all ten modeled immune populations.\n',
        'Points, individual tumors; horizontal lines, group means. Descriptive estimates.')
    if(!SHOW_CAPTION) caption <- NULL
    make_plot <- function(cells,ncol) {
      dat <- dplyr::filter(z,Cell_type %in% cells)
      dat$Panel <- factor(unname(display[dat$Cell_type]),levels=unname(display[cells]))
      dat$X <- match(as.character(dat$Group),groups)
      m <- dplyr::summarise(dplyr::group_by(dat,Panel,Group,X),Mean=mean(Fraction),.groups='drop')
      ggplot2::ggplot(dat,ggplot2::aes(X,Fraction,colour=Group))+
        ggplot2::geom_hline(yintercept=0,colour='#B4B4B4',linewidth=.35)+
        ggplot2::geom_point(position=ggplot2::position_jitter(width=.115,height=0,seed=SEED),
                           size=POINT_SIZE,alpha=.90,shape=16)+
        ggplot2::geom_segment(data=m,ggplot2::aes(x=X-.19,xend=X+.19,y=Mean,yend=Mean),
                              inherit.aes=FALSE,colour='#20252A',linewidth=.65,lineend='round')+
        ggplot2::facet_wrap(~Panel,ncol=ncol,scales='fixed')+
        ggplot2::scale_colour_manual(values=cols,guide='none')+
        ggplot2::scale_x_continuous(breaks=seq_along(groups),labels=unname(xlab[groups]),
                                   limits=c(.55,4.45),expand=ggplot2::expansion(mult=0))+
        ggplot2::scale_y_continuous(breaks=y_breaks,labels=scales::label_percent(accuracy=1),
                                   limits=c(0,Y_MAX),expand=ggplot2::expansion(mult=c(.045,.025)))+
        ggplot2::theme_bw(base_size=10)+
        ggplot2::theme(panel.grid=ggplot2::element_blank(),
          panel.border=ggplot2::element_rect(colour='#B4B4B4',linewidth=.45,fill=NA),
          panel.spacing.x=grid::unit(.38,'cm'),panel.spacing.y=grid::unit(.38,'cm'),
          strip.background=ggplot2::element_rect(fill='#F1F3F5',colour=NA),
          strip.text=ggplot2::element_text(size=10,face='plain',colour='#20252A',margin=ggplot2::margin(4,3,4,3)),
          axis.text.x=ggplot2::element_text(size=8.4,colour='#20252A',face='bold',angle=0,hjust=.5,lineheight=.9),
          axis.text.y=ggplot2::element_text(size=9,colour='#20252A'),
          axis.ticks.x=ggplot2::element_blank(),axis.ticks.y=ggplot2::element_line(colour='#888888',linewidth=.35),
          axis.ticks.length=grid::unit(2,'pt'),
          axis.title.y=ggplot2::element_text(size=11,face='bold',margin=ggplot2::margin(r=8)),
          axis.title.x=ggplot2::element_blank(),legend.position='none',
          plot.title=ggplot2::element_blank(),plot.subtitle=ggplot2::element_blank(),
          plot.caption=ggplot2::element_text(size=7.5,hjust=0,lineheight=1.1,margin=ggplot2::margin(t=7)),
          plot.caption.position='plot',plot.margin=ggplot2::margin(7,8,7,8))+
        ggplot2::labs(x=NULL,y='Relative immune fraction',caption=caption)
    }
    export <- function(p,id,w,h) {
      save_white_pdf(p, id, w, h, directory = plot_dir)
    }
    p <- make_plot(MAIN_CELLS,NCOL)
    export(p,ID,W,H)
    ps <- NULL
    if(MAKE_SUPPLEMENT) {
      # All ten populations, five per row to avoid an empty final row.
      ps <- make_plot(all_cells,5L)
      export(ps,'FigS5_cell_fractions_ALL',11,4)
    }
    readr::write_csv(dplyr::filter(z,Cell_type %in% MAIN_CELLS),file.path(out,paste0(ID,'_data.csv')))
    readr::write_csv(z,file.path(out,'FigS5_cell_fractions_ALL_data.csv'))
    readr::write_csv(summary,file.path(out,paste0(ID,'_group_summary_ALL.csv')))
    readr::write_csv(wide,file.path(out,paste0(ID,'_descriptive_contrasts_ALL.csv')))
    readr::write_csv(qc,file.path(out,paste0(ID,'_fraction_QC.csv')))
    readr::write_csv(n_group,file.path(out,paste0(ID,'_sample_counts.csv')))
    readr::write_csv(tibble::tibble(Cell_type=all_cells,In_main_figure=all_cells %in% MAIN_CELLS),
                     file.path(out,paste0(ID,'_display_selection.csv')))
    preview_plot(p)
    invisible(list(plot=p,supplementary_plot=ps,data=z,summary=summary,contrasts=wide,sample_counts=n_group))
  }

  # Generate the revised main and complete supplementary plots.
  fig5D_refined <- run_fig5D_plot(W = 7, H = 4, NCOL = 3L,
                                  Y_MAX = NULL, SHOW_N = FALSE, MAKE_SUPPLEMENT = TRUE,
                                  SHOW_CAPTION = TRUE, POINT_SIZE = 3
                                  )

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
