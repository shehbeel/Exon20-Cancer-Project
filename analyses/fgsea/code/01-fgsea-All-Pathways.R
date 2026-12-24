# Species-specific preranked fgsea using DESeq2 Wald statistics.
suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
  library(BiocParallel)
})
source(file.path(Sys.getenv('EXON20_ROOT',unset=getwd()),'utils','exon20_config.R'))
de_results <- file.path(de_dir,'results')
results_dir <- file.path(fg_dir,'results')
plots_dir <- file.path(fg_dir,'plots')
###############################################################################
## LOAD AND VALIDATE DE MANIFEST
###############################################################################
manifest_file <- file.path(de_results, 'ALL_COMPARISONS_manifest.csv')

if (!file.exists(manifest_file)) {
  stop('DE manifest not found: ', manifest_file,
       '\nComplete DESeq2 or restore the manifest before running fgsea.',
       call. = FALSE)
}

manifest <- readr::read_csv(manifest_file, show_col_types = FALSE)

required_columns <- c('Dataset', 'Species', 'Model', 'Comparison',
                      'Numerator', 'Denominator', 'Contrast_type', 'DE_file')
missing_columns <- setdiff(required_columns, names(manifest))
if (length(missing_columns) > 0L) {
  stop('Missing manifest columns: ', paste(missing_columns, collapse = ', '),
       call. = FALSE)
}
if (nrow(manifest) == 0L) stop('DE manifest is empty.', call. = FALSE)
for (column in required_columns) {
  values <- as.character(manifest[[column]])
  if (any(is.na(values) | !nzchar(trimws(values)))) {
    stop('Missing or blank values in manifest column: ', column, call. = FALSE)
  }
}
if (anyDuplicated(manifest$Comparison)) {
  stop('Duplicate Comparison identifiers in DE manifest.', call. = FALSE)
}
if (!all(manifest$Species %in% c('Human', 'Mouse'))) {
  stop('Invalid Species in manifest; expected Human or Mouse.', call. = FALSE)
}

missing_files <- manifest$DE_file[
  !file.exists(file.path(de_results, manifest$DE_file)) |
    dir.exists(file.path(de_results, manifest$DE_file))
]
if (length(missing_files) > 0L) {
  stop('Missing DE files under ', de_results, ':\n',
       paste(missing_files, collapse = '\n'), call. = FALSE)
}

message('Successfully loaded ', nrow(manifest), ' differential expression comparisons.')
print(dplyr::count(manifest, Dataset, Species, name = 'n'))
if (nrow(manifest) != 50L) {
  warning('Expected 50 comparisons for the full project; found ', nrow(manifest),
          '. Proceeding with the validated manifest.', call. = FALSE)
}

# Preserve pathway names in raw exports, harmonize only verified spelling differences for plots.
canonical <- function(x) {
  x <- str_squish(x)
  # Short labels for PD2 iron/heme pathways; retain raw GMT names in pathway.
  x <- sub('^Signaling pathways: Iron/Heme related Pathways: ', '', x)
  x <- str_replace_all(x,'Survivial','Survival')
  x <- str_replace_all(x,'Coq','CoQ')
  x <- str_replace_all(x,'Panapoptosis','PANoptosis')
  x <- str_replace_all(x,'Regulation Of','Regulation of')
  x <- str_replace_all(x,'^Innate\\s*/\\s*Adaptive\\s*/\\s*mtDNA/dsRNA Immune$','Innate / Adaptive / mtDNA/dsRNA Immune')
  x <- str_replace(x,'^Cyto-Ribosome:$','Cyto-Ribosome')
  x
}
# Prefixes from the uploaded lollipop scripts; every supplied pathway is included.
module_for <- function(x) dplyr::case_when(
  str_detect(x,'^OXPHOS') ~ 'OXPHOS',
  str_detect(x,'^Metabolism') ~ 'Metabolism',
  str_detect(x,'^(Cytosolic Protein Import|Global Translation|Cyto-Ribosome)') ~ 'Protein',
  str_detect(x,'^(ISR|UPR|mTOR|HIF|Antioxidant Defenses|Mitophagy)') ~ 'Stress_Response',
  str_detect(x,'^PANoptosis') ~ 'PANoptosis',
  str_detect(x,'^(Senescence|Extracellular Matrix|Innate|Adaptive Immune|mtDNA/dsRNA)') ~ 'Immune',
  str_detect(x,'^RAAS') ~ 'RAAS',
  str_detect(x,regex('Iron',ignore_case=TRUE)) ~ 'Iron',
  TRUE ~ 'Other')
read_gmt <- function(filename) {
  gs <- fgsea::gmtPathways(input_file(filename,file.path(data_dir,'genesets')))
  # GMTs contain trailing empty fields and repeated genes. Clean before size checks.
  gs <- lapply(gs,function(g) unique(trimws(g[!is.na(g) & nzchar(trimws(g))])))
  stopifnot(!anyDuplicated(names(gs)),!anyDuplicated(canonical(names(gs))))
  gs
}
# Import only iron/heme pathways from PD2, not the unrelated PD2 modules.
read_iron_gmt <- function(filename) {
  gs <- read_gmt(filename)
  iron <- gs[startsWith(names(gs), 'Signaling pathways: Iron/Heme related Pathways:')]
  expected <- c('Ferroptosis', 'Heme Metabolic process',
                'Intracellular Iron Homeostasis', 'Transferrin Receptor Complex')
  if (!setequal(canonical(names(iron)), expected) || length(iron) != length(expected)) {
    stop('Unexpected iron/heme pathway names in ', filename)
  }
  iron
}

gmt <- list(
  Human=c(read_gmt('24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt'),
          read_iron_gmt('PD2_Hm.gmt')),
  Mouse=c(read_gmt('24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt'),
          read_iron_gmt('PD2_Mm.gmt'))
)
for (gs in gmt) {
  stopifnot(!anyDuplicated(names(gs)), !anyDuplicated(canonical(names(gs))))
}
pathway_catalog <- imap_dfr(gmt,function(gs,species) tibble(Species=species,
                                                            pathway=names(gs),Pathway_label=canonical(names(gs)),Module=module_for(names(gs)),
                                                            GMT_size=lengths(gs),
                                                            GMT_source=dplyr::if_else(startsWith(names(gs), 'Signaling pathways: Iron/Heme related Pathways:'),
                                                                                      if (species=='Human') 'PD2_Hm.gmt' else 'PD2_Mm.gmt',
                                                                                      if (species=='Human') '24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt' else '24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt')))
write_csv(pathway_catalog,file.path(results_dir,'GMT_pathway_catalog.csv'))
print(dplyr::count(dplyr::filter(pathway_catalog,Module=='Iron'),Species,name='Iron_pathways'))

# Collapse duplicate symbols by highest normalized mean expression, NOT largest |stat|.
# Use case-insensitive keys for both species; preserve selected symbol spelling in outputs.
make_stats <- function(df) {
  df <- df %>% dplyr::filter(!is.na(Gene),nzchar(trimws(Gene)),is.finite(stat),is.finite(pvalue),is.finite(baseMean)) %>%
    dplyr::mutate(Gene=trimws(Gene),Symbol_key=toupper(Gene)) %>%
    dplyr::arrange(dplyr::desc(baseMean),GeneID) %>% dplyr::distinct(Symbol_key,.keep_all=TRUE)
  stats <- setNames(df$stat,df$Gene)
  stopifnot(length(stats)>0,!anyDuplicated(toupper(names(stats))),all(is.finite(stats)))
  list(stats=sort(stats,decreasing=TRUE), audit=df %>% dplyr::select(GeneID,Gene,baseMean,stat))
}
match_sets <- function(sets,stats) {
  lut <- setNames(names(stats),toupper(names(stats)))
  lapply(sets,function(g) {
    hits <- unname(lut[toupper(trimws(g))]); unique(hits[!is.na(hits)])
  })
}

results_list <- list(); coverage_list <- list(); rank_qc <- list()
rank_dir <- file.path(results_dir,'ranked_genes'); dir.create(rank_dir,showWarnings=FALSE)
for(i in seq_len(nrow(manifest))) {
  m <- manifest[i,]; comp <- m$Comparison[[1]]; species <- m$Species[[1]]
  message('fgsea: ',comp)
  df <- read_csv(file.path(de_results,m$DE_file[[1]]),show_col_types=FALSE)
  ranked <- make_stats(df); stats <- ranked$stats
  write_csv(ranked$audit %>% dplyr::arrange(dplyr::desc(stat)),file.path(rank_dir,paste0(comp,'_ranks.csv')))
  rank_qc[[comp]] <- tibble(Comparison=comp,DE_rows=nrow(df),Ranked_symbols=length(stats),
                            Mapped_finite_rows=sum(!is.na(df$Gene)&nzchar(trimws(df$Gene))&is.finite(df$stat)&is.finite(df$pvalue)&is.finite(df$baseMean),na.rm=TRUE),
                            Tied_stat_fraction=mean(duplicated(unname(stats))))
  gs <- gmt[[species]]; matched <- match_sets(gs,stats)
  covered <- tibble(pathway=names(gs),GMT_size=lengths(gs),Matched_size=lengths(matched)) %>%
    dplyr::mutate(Coverage=Matched_size/GMT_size,Status=dplyr::case_when(Matched_size<MIN_SIZE~'Below_minSize',
                                                                         Matched_size>MAX_SIZE~'Above_maxSize',Matched_size>=length(stats)~'Entire_ranked_universe',TRUE~'Eligible'),
                  Comparison=comp,Species=species,Module=module_for(pathway))
  eligible <- covered$pathway[covered$Status=='Eligible']
  if(!length(eligible)) stop('No eligible pathways: ',comp)
  if(sum(covered$Matched_size)>0 && length(unique(unlist(matched)))<50) warning('Low gene-set overlap: ',comp)
  # Run once over all eligible GMT pathways per comparison, then compute module BH
  # to reproduce the template's module-specific multiplicity scope as well.
  set.seed(SEED)
  res <- fgsea::fgseaMultilevel(pathways=matched[eligible],stats=stats,
                                minSize=MIN_SIZE,maxSize=MAX_SIZE,eps=0,BPPARAM=BiocParallel::SerialParam()) %>% as_tibble()
  res <- res %>% dplyr::mutate(leadingEdge=map_chr(leadingEdge,~paste(.x,collapse='; ')),
                               padj_all_GMT=padj,Module=module_for(pathway),Pathway_label=canonical(pathway)) %>%
    dplyr::group_by(Module) %>% dplyr::mutate(padj_module=p.adjust(pval,method='BH')) %>% dplyr::ungroup() %>%
    dplyr::mutate(padj=padj_module, # template-compatible; full-GMT adjustment separately saved
                  Dataset=m$Dataset[[1]],Species=species,Model=m$Model[[1]],Comparison=comp,
                  Numerator=m$Numerator[[1]],Denominator=m$Denominator[[1]],Contrast_type=m$Contrast_type[[1]],
                  FDR_025=!is.na(padj)&padj<FDR_GSEA,FDR_005=!is.na(padj)&padj<0.05) %>%
    dplyr::left_join(covered %>% dplyr::select(pathway,GMT_size,Matched_size,Coverage),by='pathway') %>%
    dplyr::mutate(Small_set=Matched_size<10) %>% dplyr::arrange(Module,padj)
  covered$Status[covered$pathway %in% res$pathway[is.finite(res$pval)&is.finite(res$NES)]] <- 'Tested'
  covered$Status[covered$Status=='Eligible'] <- 'No_finite_result'
  coverage_list[[comp]] <- covered; results_list[[comp]] <- res
  write_csv(res,file.path(results_dir,paste0(comp,'_fgsea_ALL.csv')))
  for(mod in unique(res$Module)) write_csv(dplyr::filter(res,Module==mod),
                                           file.path(results_dir,paste0(comp,'_fgsea_',mod,'.csv')))
}
all <- dplyr::bind_rows(results_list) %>% dplyr::mutate(padj_global=p.adjust(pval,method='BH'))
write_csv(all,file.path(results_dir,'ALL_COMPARISONS_fgsea_ALL.csv'))
write_csv(dplyr::bind_rows(coverage_list),file.path(results_dir,'ALL_COMPARISONS_pathway_coverage.csv'))
write_csv(dplyr::bind_rows(rank_qc),file.path(results_dir,'ALL_COMPARISONS_rank_QC.csv'))
for(mod in unique(all$Module)) write_csv(dplyr::filter(all,Module==mod),
                                         file.path(results_dir,paste0('ALL_COMPARISONS_fgsea_',mod,'.csv')))

# Lollipop plots: one model/module at a time, up to five contrasts per panel.
# All finite NES displayed; module-adjusted FDR by default, as in template.
# Set PLOT_FDR_COLUMN <- 'padj_all_GMT' for a stricter family of tests.
PLOT_FDR_COLUMN <- 'padj_module'
all <- all %>% dplyr::mutate(Plot_FDR=.data[[PLOT_FDR_COLUMN]],
                             Significance=dplyr::case_when(is.na(Plot_FDR)~'FDR unavailable',Plot_FDR<FDR_GSEA~'FDR < 0.25',TRUE~'FDR >= 0.25'),
                             Significance=factor(Significance,levels=c('FDR < 0.25','FDR >= 0.25','FDR unavailable')))
# Shared symmetric NES axis and color scale across every lollipop plot.
nes_max <- max(abs(all$NES[is.finite(all$NES)]),na.rm=TRUE)
stopifnot(is.finite(nes_max),nes_max>0)
nes_lim <- ceiling(nes_max*2)/2
for(mod in unique(all$Module)) {
  order <- unique(pathway_catalog$Pathway_label[pathway_catalog$Module==mod])
  for(model in unique(all$Model)) {
    dat <- all %>% dplyr::filter(Module==mod,Model==model,is.finite(NES))
    if(!nrow(dat)) next
    comps <- manifest$Comparison[manifest$Model==model & manifest$Comparison %in% dat$Comparison]
    chunks <- split(comps,ceiling(seq_along(comps)/5))
    for(k in seq_along(chunks)) {
      ids <- chunks[[k]]
      labels <- manifest %>% dplyr::filter(Comparison %in% ids) %>%
        dplyr::mutate(Label=paste0(Numerator,'\nvs ',Denominator,
                                   dplyr::if_else(Contrast_type=='Treatment_vs_control_unmatched_time',' *','')))
      shown <- order[order %in% dat$Pathway_label]
      d <- dat %>% dplyr::filter(Comparison %in% ids) %>%
        dplyr::mutate(Comparison=factor(Comparison,levels=ids),Pathway_label=factor(Pathway_label,levels=rev(shown)),
                      Point_FDR=dplyr::if_else(is.na(Plot_FDR),1,Plot_FDR))
      p <- ggplot(d,aes(y=Pathway_label,x=NES))+
        geom_vline(xintercept=0,linewidth=0.3)+
        geom_segment(aes(x=0,xend=NES,yend=Pathway_label,color=NES,linetype=Significance),linewidth=0.65)+
        geom_point(aes(color=NES,size=Point_FDR,shape=Significance),fill='white',stroke=0.8)+
        scale_color_gradient2(low='navy',mid='grey85',high='firebrick3',midpoint=0,limits=c(-nes_lim,nes_lim))+
        scale_x_continuous(limits=c(-nes_lim,nes_lim))+
        scale_y_discrete(drop=FALSE)+
        scale_size_continuous(range=c(2,5),trans='reverse',limits=c(0,1),name='FDR')+
        scale_shape_manual(values=c('FDR < 0.25'=16,'FDR >= 0.25'=21,'FDR unavailable'=4),drop=FALSE)+
        scale_linetype_manual(values=c('FDR < 0.25'='solid','FDR >= 0.25'='dashed','FDR unavailable'='dotted'),drop=FALSE)+
        facet_wrap(~Comparison,nrow=1,drop=FALSE,labeller=labeller(Comparison=setNames(labels$Label,labels$Comparison)))+
        theme_bw(base_size=10)+theme(strip.text=element_text(face='bold',size=8),
                                     strip.background=element_rect(fill=if(unique(d$Species)=='Mouse') '#F6D3B3' else 'lightblue'),
                                     panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),legend.position='bottom')+
        labs(title=paste(model,'|',gsub('_',' ',mod)),subtitle=paste(unique(d$Dataset),unique(d$Species)),
             x='Normalized enrichment score (NES)',y=NULL,caption=paste0('FDR scope: ',PLOT_FDR_COLUMN,
                                                                         '. Blank = not tested or no finite NES. * Unmatched control time.'))
      ggsave(file.path(plots_dir,paste0(safe_name(model),'_',mod,'_part',k,'_lollipop.pdf')),p,
             width=max(8,4.5+2.5*length(ids)),height=max(5,2.5+0.24*length(shown)),limitsize=FALSE)
    }
  }
}
# Combined NES heatmap, one module per page/file, using all contrasts.
for(mod in unique(all$Module)) {
  d <- all %>% dplyr::filter(Module==mod,is.finite(NES)) %>%
    dplyr::mutate(Comparison=factor(Comparison,levels=manifest$Comparison),
                  Pathway_label=factor(Pathway_label,levels=rev(unique(pathway_catalog$Pathway_label[pathway_catalog$Module==mod]))),
                  Mark=dplyr::case_when(padj_module<0.05~'**',padj_module<0.25~'*',TRUE~''))
  if(!nrow(d)) next
  p <- ggplot(d,aes(Comparison,Pathway_label,fill=NES))+geom_tile(color='grey90',linewidth=0.15)+
    geom_text(aes(label=Mark),size=2.5)+
    scale_fill_gradient2(low='navy',mid='white',high='firebrick3',limits=c(-nes_lim,nes_lim))+
    facet_grid(.~Model,scales='free_x',space='free_x')+
    scale_x_discrete(labels=function(x) str_wrap(sub('^GSE[0-9]+_[^_]+_','',x),width=28))+
    theme_bw(base_size=9)+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=6),
                                panel.grid=element_blank(),strip.text=element_text(face='bold',size=8))+
    labs(title=paste('All comparisons |',mod),x=NULL,y=NULL,caption='* module FDR < 0.25; ** < 0.05; blank cells = missing or untested')
  ggsave(file.path(plots_dir,paste0('ALL_COMPARISONS_',mod,'_NES_heatmap.pdf')),p,
         width=max(12,4+0.35*nrow(manifest)),height=max(6,4+0.22*dplyr::n_distinct(d$Pathway_label)),limitsize=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(results_dir,'fgsea_sessionInfo.txt'))
message('fgsea complete: ',dplyr::n_distinct(all$Comparison),' comparisons')

