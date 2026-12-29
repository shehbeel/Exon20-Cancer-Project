# Run from the project root, or set EXON20_ROOT to its absolute path.
root <- normalizePath(Sys.getenv("EXON20_ROOT",unset=getwd()),mustWork=TRUE)
source(file.path(root,"utils","01-supplementary-helpers.R"),local=TRUE)
start_figure("FigS1")
# S1 | Global landscape, QC and multiplicity sensitivity.
d <- fgsea_data(); meta <- comparison_meta()
# a: use individual sample IDs rather than summing shared contrast denominators.
h <- read_input('Fig2C_ALL_sample_scores.csv','Fig2C',c('Sample_id','Group','Model','Species')) %>% dplyr::select(Sample_id,Group,Model,Species)
m <- read_input('Fig4D_ALL_sample_scores.csv','Fig4D',c('Sample_id','Group','Model')) %>% transmute(Sample_id,Group,Model,Species='Mouse')
samples <- distinct(bind_rows(h,m)); stopifnot(!anyDuplicated(samples[c('Species','Model','Sample_id')]))
counts <- count(samples,Species,Model,Group,name='N') %>% mutate(Model=model_label(Model))
p <- ggplot(counts,aes(N,Group,fill=Species))+geom_col(width=.7)+geom_text(aes(label=N),hjust=-.25,size=3.5)+facet_wrap(~Model,scales='free_y',ncol=2)+scale_fill_manual(values=SPECIES)+scale_x_continuous(expand=expansion(mult=c(0,.2)),breaks=breaks_pretty(n=4))+base_theme+labs(x='Biological samples',y=NULL,fill=NULL)
save_panel(p,'FigS1A_sample_distribution',counts,11,10)
# b: counts of DE genes at the original DE FDR threshold.
de <- read_input('ALL_COMPARISONS_DE_summary.csv',required=c('Comparison','Model','Species','Up_FDR_001','Down_FDR_001')) %>% left_join(dplyr::select(meta,Comparison,Label),by='Comparison') %>% pivot_longer(c(Up_FDR_001,Down_FDR_001),names_to='Direction',values_to='N') %>% mutate(Direction=ifelse(Direction=='Up_FDR_001','Up','Down'),Signed=ifelse(Direction=='Up',N,-N),Contrast=paste(Model,Label,sep=' | '))
p <- ggplot(de,aes(Contrast,Signed,fill=Direction))+geom_col(width=.75)+coord_flip()+facet_grid(Species~.,scales='free_y',space='free_y')+scale_y_continuous(labels=function(x) abs(x))+scale_fill_manual(values=c(Up=PURPLE,Down=TEAL))+base_theme+theme(axis.text.y=element_text(size=8))+labs(x=NULL,y='Differentially expressed genes (q < 0.01)',fill=NULL)
save_panel(p,'FigS1B_DE_counts',de,12,16)
# c: complete pathway landscape, one vector PDF per module to retain legibility.
# A blank cell means unavailable; no significance-based pathway selection.
meta <- arrange(meta,Species,Model,Contrast_type,Drug,Time,Comparison) %>% mutate(Contrast=factor(Comparison,levels=Comparison))
cl <- setNames(paste(meta$Model,meta$Label,sep=' | '),meta$Comparison)
for(mod in unique(as.character(d$Module))) {
 z <- filter(d,Module==mod) %>% mutate(Contrast=factor(Comparison,levels=levels(meta$Contrast)),Pathway=factor(Pathway_label,levels=rev(sort(unique(Pathway_label)))),Mark=case_when(padj_module<.05~'**',padj_module<FDR~'*',TRUE~''))
 p <- ggplot(z,aes(Contrast,Pathway,fill=NES))+geom_tile(colour='grey90',linewidth=.1)+geom_text(aes(label=Mark),size=2)+nes_scale(d$NES)+scale_x_discrete(labels=cl,drop=FALSE)+base_theme+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=7),axis.text.y=element_text(size=8),panel.background=element_rect(fill=GREY))+labs(x=NULL,y=NULL,caption='Module BH q < 0.25 (*), q < 0.05 (**); gray = unavailable. All eligible tests.')
 save_panel(p,paste0('FigS1C_complete_NES_',mod),z,22,max(7,.25*n_distinct(z$Pathway)+4.5))
}
# d: compare existing adjustment families at both thresholds; same finite tests.
qcols <- c('padj_module','padj_all_GMT','padj_global')
q <- d %>% pivot_longer(all_of(qcols),names_to='Scope',values_to='Q') %>% mutate(Scope=factor(Scope,levels=qcols,labels=c('Module','Whole library','Global')))
rob <- bind_rows(lapply(c(.25,.05),function(th) q %>% group_by(Scope) %>% summarise(Eligible=sum(is.finite(Q)),Up=sum(is.finite(Q)&Q<th&NES>0),Down=sum(is.finite(Q)&Q<th&NES<0),.groups='drop') %>% mutate(Threshold=paste0('q < ',th)))) %>% pivot_longer(c(Up,Down),names_to='Direction',values_to='N')
p <- ggplot(rob,aes(Scope,N,fill=Direction))+geom_col()+facet_wrap(~Threshold)+scale_fill_manual(values=c(Up=PURPLE,Down=TEAL))+base_theme+labs(x=NULL,y='Supported pathway–contrast tests',fill=NULL)
save_panel(p,'FigS1D_FDR_scope',rob,9,4.5)
# e: module/species fractions at q < .05, using the original module adjustment.
z <- d %>% group_by(Species,Module_display) %>% summarise(Tested=n(),Up=sum(padj_module<.05&NES>0),Down=sum(padj_module<.05&NES<0),.groups='drop') %>% pivot_longer(c(Up,Down),names_to='Direction',values_to='Significant') %>% mutate(Fraction=Significant/Tested*ifelse(Direction=='Up',1,-1))
p <- ggplot(z,aes(Module_display,Fraction,fill=Direction))+geom_col()+facet_wrap(~Species)+coord_flip()+scale_x_discrete(limits=rev)+scale_y_continuous(labels=function(x) percent(abs(x)))+scale_fill_manual(values=c(Up=PURPLE,Down=TEAL))+base_theme+labs(x=NULL,y='Fraction of eligible tests (q < 0.05)',fill=NULL)
save_panel(p,'FigS1E_stringent_module_fractions',z,9,5)
# f: sizes of tested sets (not the untested GMT universe).
z <- mutate(d,Size_bin=cut(Matched_size,breaks=c(0,4,9,14,49,99,500,Inf),labels=c('1–4','5–9','10–14','15–49','50–99','100–500','>500'))) %>% count(Species,Size_bin,name='Tests')
p <- ggplot(z,aes(Size_bin,Tests,fill=Species))+geom_col(position='dodge')+scale_fill_manual(values=SPECIES)+base_theme+labs(x='Matched gene-set size',y='Pathway–contrast tests',fill=NULL)
save_panel(p,'FigS1F_gene_set_size',z,8,4.5)
# g: sensitivity using existing p-values only; explicitly NOT a new fgsea run.
z <- bind_rows(lapply(c(1L,10L,15L),function(k) d %>% filter(Matched_size>=k,is.finite(pval)) %>% group_by(Comparison) %>% mutate(Q_restricted=p.adjust(pval,'BH')) %>% ungroup() %>% mutate(Min_matched=k)))
write_result(z,'FigS1G_size_restricted_tests')
a <- z %>% group_by(Min_matched,Species) %>% summarise(Eligible=n(),Supported=sum(Q_restricted<.05),Fraction=Supported/Eligible,.groups='drop')
p <- ggplot(a,aes(factor(Min_matched),Fraction,fill=Species))+geom_col(position='dodge')+scale_fill_manual(values=SPECIES)+scale_y_continuous(labels=label_percent())+base_theme+labs(x='Minimum matched genes',y='Supported fraction (q < 0.05)',fill=NULL,caption='Existing nominal P values; BH recalculated within each contrast after filtering. Not an fgsea rerun.')
save_panel(p,'FigS1G_size_restricted_FDR',a,7,4.5)
# Optional existing PCA and QC: do not invent data when missing.
qdir <- file.path(ROOT,'analyses','de-analysis','results'); pdir <- file.path(ROOT,'analyses','de-analysis','plots')
qcfiles <- if(dir.exists(qdir)) list.files(qdir,pattern='_QC\\.csv$',full.names=TRUE) else character()
qcfiles <- qcfiles[!grepl('ALL_COMPARISONS',basename(qcfiles))]
if(length(qcfiles)) {
 qc <- bind_rows(lapply(qcfiles,function(f){ x<-read_csv(f,show_col_types=FALSE); if(!all(c('Sample_id','Group','Library_size','Size_factor')%in%names(x))) return(NULL); mutate(x,Model_file=sub('_QC\\.csv$','',basename(f))) }))
 if(nrow(qc)) { z <- pivot_longer(qc,c(Library_size,Size_factor),names_to='Metric',values_to='Value'); p<-ggplot(z,aes(Group,Value))+geom_point(position=position_jitter(width=.12,height=0,seed=42),colour=TEAL,size=2)+facet_grid(Metric~Model_file,scales='free')+base_theme+theme(axis.text.x=element_text(angle=90,hjust=1,size=7))+labs(x=NULL,y=NULL); save_panel(p,'FigS1H_library_QC',z,19,6) }
}
pca <- if(dir.exists(pdir)) list.files(pdir,pattern='_PCA\\.pdf$',full.names=TRUE) else character()
if(length(pca)) file.copy(pca,file.path(OUT,'plots',paste0('FigS1I_',basename(pca))),overwrite=TRUE)
write_result(tibble(QC_files=length(qcfiles),Existing_PCA_PDFs=length(pca)),'FigS1_optional_QC_status')
# Preserve the legacy complete/representative heatmaps when available. They are
# additional archived plots; the module-wise panels above remain the reproducible set.
legacy <- c('SuppFig1C_global_NES.pdf','SuppFig1C_representative_NES.pdf')
for(nm in legacy) {
 f <- file.path(c(file.path(FIGDIR,'Fig1C','plots'),file.path(FIGDIR,'plots')),nm)
 f <- f[file.exists(f)]
 if(length(f)) file.copy(f[1],file.path(OUT,'plots',nm),overwrite=TRUE)
}
finish_figure()
