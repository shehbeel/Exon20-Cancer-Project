# Run from the project root, or set EXON20_ROOT to its absolute path.
root <- normalizePath(Sys.getenv("EXON20_ROOT",unset=getwd()),mustWork=TRUE)
source(file.path(root,"utils","01-supplementary-helpers.R"),local=TRUE)
start_figure("FigS4")
# S4 | Resistance-associated MITRA–ER divergence.
x <- read_input('Fig4D_ALL_sample_scores.csv','Fig4D')
# Retain the existing group-wise supplementary panel under its original filename.
z <- read_input('FigS4_program_scores_by_group_data.csv','Fig4D',optional=TRUE)
if(is.null(z)) z <- x %>% dplyr::select(Sample_id,Group,MITRA,ER_proteostasis) %>% pivot_longer(c(MITRA,ER_proteostasis),names_to='Program',values_to='Score')
z$Program <- factor(gsub('_',' ',z$Program),levels=c('MITRA','ER proteostasis'))
reuse_panel('FigS4_program_scores_by_group','Fig4D',score_group_plot(z,2,'Individual tumors; horizontal bars indicate means. Same scores as Fig. 4d.'),z,7.5,3.8)
# a: individual components; retain all samples and the original score scale.
comp <- c(CORE,'UPR MT/ER: Target-Gene: UPR ER'); stopifnot(all(comp%in%names(x)))
z <- x %>% dplyr::select(Sample_id,Group,all_of(comp)) %>% pivot_longer(all_of(comp),names_to='Program',values_to='Score') %>% mutate(Program=factor(Program,levels=comp,labels=c(unname(CORE_LABEL),'ER UPR targets')))
save_panel(score_group_plot(z,3),'FigS4A_individual_components',z,12,7)
# b: existing MITRA and ER scores; panel file above is S4b.
# c/d: full gene-level family and correction sensitivity; not a selected-gene claim.
g <- read_input('Fig4C_ER_gene_tests_ALL.csv','Fig4C')
z <- mutate(g,Label=reorder(Symbol,Wald),Support=ifelse(flag(Concordant_LE),'Concordant leading edge','No concordant leading edge'))
p <- ggplot(z,aes(Label,Wald,fill=Support))+geom_col()+coord_flip()+scale_fill_manual(values=c('Concordant leading edge'=TEAL,'No concordant leading edge'=GREY))+base_theme+labs(x=NULL,y='Resistance vs TAK Wald statistic',fill=NULL,caption='Complete curated ER candidate family; leading-edge support is descriptive.')
save_panel(p,'FigS4C_ER_complete_gene_tests',z,7.5,8)
q_panel(g,'FigS4D_ER_BY_BH','Q_BY','Q_BH','Symbol')
# e: gene-set coverage and overlap-removal sensitivity.
z <- read_input('Fig4D_signature_coverage.csv','Fig4D') %>% mutate(Pathway=factor(Pathway,levels=rev(comp)),Fraction=Final/GMT)
p <- ggplot(z,aes(Pathway,Fraction))+geom_col(fill=TEAL,width=.65)+geom_text(aes(label=paste0(Final,'/',GMT)),hjust=-.05,size=3.6)+coord_flip()+scale_y_continuous(labels=label_percent(),limits=c(0,1.19))+base_theme+labs(x=NULL,y='Final scoring-gene fraction',caption='Denominator: full curated signature; see CSV for removed overlap counts.')
save_panel(p,'FigS4E_signature_coverage',z,9,4.5)
z <- bind_rows(transmute(x,Sample_id,Group,Definition='ER overlap removed',MITRA,ER=ER_proteostasis),transmute(x,Sample_id,Group,Definition='Original signatures',MITRA=MITRA_original,ER=ER_original))
p <- ggplot(mutate(z,Group=group_label(Group)),aes(MITRA,ER,colour=Group))+geom_hline(yintercept=0,colour='grey75',linetype=2)+geom_vline(xintercept=0,colour='grey75',linetype=2)+geom_point(size=3)+facet_wrap(~Definition)+scale_colour_manual(values=GROUPS)+base_theme+labs(x='MITRA expression score',y='ER proteostasis score',colour=NULL,caption='Same individual tumors; original and overlap-controlled signatures.')
save_panel(p,'FigS4F_overlap_sensitivity',z,10,5)
write_result(z %>% group_by(Definition) %>% summarise(N=n(),Rho=cor(MITRA,ER,method='spearman',use='complete.obs'),.groups='drop'),'FigS4F_correlations')
finish_figure()
