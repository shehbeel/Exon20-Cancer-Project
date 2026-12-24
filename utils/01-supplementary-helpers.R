# Exon20-Cancer-Project | Supplementary figure utilities.
# Read existing exported results; no changes to the main figure helper or data.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
})
ROOT <- normalizePath(Sys.getenv('EXON20_ROOT', unset=getwd()), mustWork=TRUE)
FIGDIR <- file.path(ROOT,'analyses','manuscript-figures')
INPUT <- Sys.getenv('EXON20_SUPP_INPUTS', unset=file.path(ROOT,'data','supplementary-inputs','results'))
# Paths are deliberately restricted to original main-figure and upstream folders.
# An explicitly provided snapshot wins, avoiding mixing archived and later versions.
find_input <- function(name, panel=NULL, optional=FALSE) {
  snapshot <- if(dir.exists(INPUT)) list.files(INPUT,recursive=TRUE,full.names=TRUE) else character()
  a <- snapshot[basename(snapshot)==name]
  if(length(a)>1 && !is.null(panel)) {
    hit <- a[tolower(basename(dirname(a)))==tolower(panel)]
    if(length(hit)) a <- hit
  }
  if(length(a)>1) stop('Ambiguous snapshot input: ',name,'; set EXON20_SUPP_INPUTS to the correct results folder.')
  if(!length(a)) {
    roots <- c(if(!is.null(panel)) file.path(FIGDIR,panel,'results'),
               file.path(FIGDIR,'results'),file.path(ROOT,'analyses','fgsea','results'),
               file.path(ROOT,'analyses','de-analysis','results'),file.path(ROOT,'data','validation'),file.path(ROOT,'results'))
    a <- file.path(roots,name); a <- a[file.exists(a)]
    if(length(a)>1) { h <- unname(tools::md5sum(a)); if(length(unique(h))>1) stop('Conflicting live inputs for ',name,': ',paste(a,collapse='; ')); a <- a[1] }
  }
  if(!length(a)) {if(optional) return(NULL); stop('Missing input: ',name,' (',panel,'). See supplementary README.')}
  normalizePath(a[1],mustWork=TRUE)
}
input_log <- tibble(File=character(),Path=character(),MD5=character())
read_input <- function(name,panel=NULL,required=character(),optional=FALSE) {
  f <- find_input(name,panel,optional); if(is.null(f)) return(NULL)
  x <- readr::read_csv(f,show_col_types=FALSE,guess_max=100000,name_repair='check_unique')
  if(!all(required %in% names(x))) stop('Missing columns in ',name,': ',paste(setdiff(required,names(x)),collapse=', '))
  input_log <<- bind_rows(input_log,tibble(File=name,Path=f,MD5=unname(tools::md5sum(f))))
  x
}
start_figure <- function(id) {
  OUT <<- file.path(FIGDIR,id); dir.create(file.path(OUT,'plots'),recursive=TRUE,showWarnings=FALSE)
  dir.create(file.path(OUT,'results'),recursive=TRUE,showWarnings=FALSE)
}
write_result <- function(x,id) write_csv(x,file.path(OUT,'results',paste0(id,'.csv')))
save_panel <- function(p,id,data=NULL,w=8,h=5) {
  if(!is.null(data)) write_result(data,paste0(id,'_data'))
  ggsave(file.path(OUT,'plots',paste0(id,'.pdf')),p,width=w,height=h,units='in',device='pdf',bg='white',limitsize=FALSE)
  invisible(p)
}
finish_figure <- function() {
  write_result(distinct(input_log),'input_provenance'); writeLines(capture.output(sessionInfo()),file.path(OUT,'results','session_info.txt'))
}
# Keep legacy supplementary plots if the original PDF exists; otherwise use CSV redraw.
reuse_panel <- function(id,panel,p,data,w,h) {
  target <- file.path(OUT,'plots',paste0(id,'.pdf'))
  paths <- c(file.path(FIGDIR,panel,'plots',paste0(id,'.pdf')),file.path(FIGDIR,'plots',paste0(id,'.pdf')),file.path(FIGDIR,paste0(id,'.pdf')))
  paths <- paths[file.exists(paths)]
  if(length(paths) && Sys.getenv('EXON20_REUSE_PDF','1')=='1') {
    if(!file.copy(paths[1],target,overwrite=TRUE)) stop('Unable to copy ',paths[1])
    write_result(tibble(Mode='Copied existing PDF',Source=paths[1],MD5=unname(tools::md5sum(paths[1]))),paste0(id,'_plot_provenance'))
    write_result(data,paste0(id,'_data'))
  } else {
    save_panel(p,id,data,w,h)
    write_result(tibble(Mode='Redrawn from exported CSV',Source=NA_character_,MD5=NA_character_),paste0(id,'_plot_provenance'))
  }
}
TEAL <- '#287D8E'; PURPLE <- '#AA4499'; GREY <- '#9CA3AF'; WHITE <- '#FFFFFF'
SPECIES <- c(Human='#3C5488',Mouse='#D55E00')
GROUPS <- c(Vehicle='#9CA3AF',TAK='#315A94',TDM1='#CB9867',Combo='#39856B',Resistance='#AA4499')
MODELS <- c('NCI-H2170-YVMA','NCI-H1781','AU565','OE19','CTG-2534','HER2-YVMA-GEMM')
MODULES <- c('Protein','OXPHOS','Metabolism','Stress Response','Immune','PANoptosis','Iron','RAAS')
CORE <- c('OXPHOS','OXPHOS: MT-Ribosome','Cyto-Ribosome: Biogenesis','Cytosolic Protein Import')
CORE_LABEL <- setNames(c('OXPHOS','Mitochondrial ribosome','Cytosolic ribosome biogenesis','Protein import'),CORE)
FDR <- .25; GENE_FDR <- .05
base_theme <- theme_bw(base_size=14)+theme(panel.grid=element_blank(),panel.border=element_rect(colour='grey60',linewidth=.4),strip.background=element_rect(fill='#F1F3F5',colour=NA),strip.text=element_text(size=14,face='bold'),axis.text=element_text(size=12,colour='black'),axis.title=element_text(size=14),legend.position='bottom',legend.text=element_text(size=12),legend.title=element_text(size=13),plot.title=element_blank(),plot.caption=element_text(size=10,hjust=0),plot.caption.position='plot',plot.margin=margin(8,12,8,8))
nes_scale <- function(x) { lim <- max(abs(x[is.finite(x)])); if(!is.finite(lim)||lim==0) lim <- 1; scale_fill_gradient2(low=TEAL,mid='white',high=PURPLE,midpoint=0,limits=c(-lim,lim),na.value=GREY,name='NES') }
module_label <- function(x) factor(gsub('_',' ',x,fixed=TRUE),levels=MODULES)
model_label <- function(x) factor(x,levels=unique(c(MODELS,as.character(x))))
group_label <- function(x) factor(x,levels=names(GROUPS))
flag <- function(x) !is.na(x)&as.character(x)%in%c('TRUE','True','true','1')
fgsea_data <- function() {
  x <- read_input('ALL_fgsea_merged_results.csv',required=c('Species','Model','Comparison','Module','Pathway_label','NES','pval','padj_module','padj_all_GMT','padj_global','Matched_size'))
  x <- filter(x,is.finite(NES),is.finite(padj_module),Matched_size>=1)
  if(anyDuplicated(x[c('Comparison','Pathway_label')])) stop('Duplicate comparison/pathway labels.')
  mutate(x,Module_display=module_label(Module),Model=model_label(Model))
}
comparison_meta <- function() {
  # Metadata includes original control matching and treatment times.
  z <- read_input('comparison_inventory.csv','Fig2A',required=c('Comparison','Species','Model','Time','Drug','Label','Contrast_type'),optional=TRUE)
  if(is.null(z)) {
    z <- read_input('ALL_COMPARISONS_manifest.csv',required=c('Comparison','Species','Model','Numerator','Denominator','Contrast_type'))
    z <- mutate(z,Time=suppressWarnings(as.numeric(sub('^.*_([0-9.]+)h$','\\1',Numerator))),Drug=sub('_.*$','',Numerator),Label=paste(gsub('_',' ',Numerator), 'vs',gsub('_',' ',Denominator)),Unmatched=Contrast_type=='Treatment_vs_control_unmatched_time')
  }
  stopifnot(!anyDuplicated(z$Comparison)); z
}
cor_panel <- function(x,id) {
  z <- x %>% dplyr::select(Model,N,Rho,Rho_within_group) %>% pivot_longer(c(Rho,Rho_within_group),names_to='Analysis',values_to='Rho') %>% mutate(Model=model_label(Model),Analysis=factor(Analysis,levels=c('Rho','Rho_within_group'),labels=c('All samples','Group-centered residuals')))
  p <- ggplot(z,aes(Model,Rho,fill=Analysis))+geom_hline(yintercept=0,colour='grey60')+geom_col(position=position_dodge(width=.78),width=.67)+coord_flip()+scale_y_continuous(limits=c(-1,1),breaks=seq(-1,1,.5))+scale_x_discrete(limits=rev)+scale_fill_manual(values=c('All samples'=TEAL,'Group-centered residuals'=PURPLE))+base_theme+labs(x=NULL,y='Spearman correlation',fill=NULL,caption='Descriptive correlations; group-centered scores remove treatment-group means.')
  save_panel(p,id,z,8,4.5)
}
replication_panel <- function(x,id) {
  z <- pivot_longer(x,c(Selected_BY,Selected_BH),names_to='Correction',values_to='Selected') %>% mutate(Correction=factor(Correction,levels=c('Selected_BY','Selected_BH'),labels=c('BY','BH')))
  p <- ggplot(z,aes(factor(Required_models),Selected,fill=Correction))+geom_col(position=position_dodge(.8),width=.7)+geom_text(aes(label=Selected),position=position_dodge(.8),vjust=-.35,size=3.4)+scale_fill_manual(values=c(BY=TEAL,BH=GREY))+scale_y_continuous(expand=expansion(mult=c(0,.17)))+base_theme+labs(x='Minimum number of models',y='Selected genes',fill='Correction',caption='Directional partial conjunction; adjusted q < 0.05.')
  save_panel(p,id,z,7,4)
}
q_panel <- function(x,id,qby,qbh,gene) {
  z <- transmute(x,Gene=.data[[gene]],BY=.data[[qby]],BH=.data[[qbh]]) %>% mutate(BY_plot=pmax(BY,1e-300),BH_plot=pmax(BH,1e-300))
  p <- ggplot(z,aes(-log10(BH_plot),-log10(BY_plot)))+geom_abline(slope=1,intercept=0,colour='grey65')+geom_hline(yintercept=-log10(GENE_FDR),linetype=2,colour=PURPLE)+geom_vline(xintercept=-log10(GENE_FDR),linetype=2,colour=PURPLE)+geom_point(colour=TEAL,size=2,alpha=.75)+base_theme+labs(x=expression(-log[10]~BH~q),y=expression(-log[10]~BY~q),caption='Dashed lines: q = 0.05; each point is one candidate gene.')
  save_panel(p,id,z,5.5,5)
}
treatment_cor_panel <- function(x,id) {
  z <- mutate(x,Model=model_label(Model),Treatment=as.character(Treatment))
  p <- ggplot(z,aes(Treatment,Model,fill=Rho))+geom_tile(colour='white')+geom_text(aes(label=ifelse(is.finite(Rho),sprintf('%.2f\n(n=%s)',Rho,N),paste0('NA\n(n=',N,')'))),size=3.2)+scale_fill_gradient2(low=TEAL,mid='white',high=PURPLE,limits=c(-1,1),na.value=GREY,name='Spearman rho')+base_theme+labs(x=NULL,y=NULL,caption='Descriptive correlations within treatment categories; NA = unavailable.')
  save_panel(p,id,z,7.5,5)
}
coverage_panel <- function(x, id, label) {
  
  z <- transmute(
    x,
    Signature = .data[[label]],
    Total_Genes,
    Tested_Genes,
    Selected_Genes,
    Testing_fraction = Tested_Genes / Total_Genes,
    Selection_fraction = Selected_Genes / Total_Genes
  )
  
  zz <- pivot_longer(
    z,
    c(Testing_fraction, Selection_fraction),
    names_to = "Measure",
    values_to = "Fraction"
  )
  
  p <- ggplot(
    zz,
    aes(Signature, Fraction, fill = Measure)
  ) +
    
    geom_col(
      position = position_dodge(0.8),
      width = 0.7
    ) +
    
    coord_flip() +
    
    scale_y_continuous(
      labels = label_percent(),
      limits = c(0, 1)
    ) +
    
    # Explicitly match colors, breaks and legend labels
    scale_fill_manual(
      values = c(
        Testing_fraction = GREY,
        Selection_fraction = TEAL
      ),
      breaks = c(
        "Testing_fraction",
        "Selection_fraction"
      ),
      labels = c(
        "Tested",
        "Selected"
      )
    ) +
    
    base_theme +
    
    labs(
      x = NULL,
      y = "Fraction of complete gene set",
      fill = NULL
    )
  
  save_panel(p, id, zz, 8, 4.5)
}
score_group_plot <- function(z,ncol=2,caption='Individual tumors; bars indicate group means.') {
  ggplot(mutate(z,Group=group_label(Group)),aes(Group,Score,colour=Group))+geom_hline(yintercept=0,linetype=2,colour='grey70')+geom_point(position=position_jitter(width=.09,height=0,seed=42),size=3)+stat_summary(fun=mean,geom='crossbar',width=.55,colour='#20252A',linewidth=.5)+facet_wrap(~Program,ncol=ncol)+scale_colour_manual(values=GROUPS)+base_theme+theme(legend.position='none',axis.text.x=element_text(angle=45,hjust=1))+labs(x=NULL,y='Expression score',caption=caption)
}
