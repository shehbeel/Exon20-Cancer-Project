# Run from the project root, or set EXON20_ROOT to its absolute path.
root <- normalizePath(Sys.getenv("EXON20_ROOT",unset=getwd()),mustWork=TRUE)
source(file.path(root,"utils","01-supplementary-helpers.R"),local=TRUE)
start_figure("FigS6")
# S6 | Cross-species conservation and component-level robustness.
pre <- 'Fig6B_MGI_conserved_candidates_'
a <- read_input(paste0(pre,'all_candidates.csv'),'Fig6B'); pairs <- read_input(paste0(pre,'all_gene_pathway_pairs.csv'),'Fig6B')
stopifnot(!anyDuplicated(a[c('Human','Mouse')]),!anyDuplicated(pairs[c('Human','Mouse','Key')]))
# a: all candidates, including below-threshold recurrence. Pages by gene blocks.
a <- arrange(a,desc(Max_same_path_models),Human) %>% mutate(Page=ceiling(row_number()/35))
for(pg in unique(a$Page)) {
 aa <- filter(a,Page==pg); z <- semi_join(pairs,aa,by=c('Human','Mouse')) %>% mutate(Gene=factor(Human,levels=rev(aa$Human)),Support=ifelse(flag(Recurrent),'At least 3 models','Below threshold'))
 p <- ggplot(z,aes(Display,Gene))+geom_point(aes(size=Models,fill=Support),shape=21,colour=TEAL,stroke=.65)+scale_size_continuous(breaks=1:5,limits=c(1,5),range=c(1.8,5.5))+scale_fill_manual(values=c('At least 3 models'=TEAL,'Below threshold'='white'))+base_theme+theme(axis.text.y=element_text(size=9),axis.text.x=element_text(angle=25,hjust=1,size=11))+labs(x=NULL,y=NULL,size='Human models',fill=NULL,caption='Same-pathway ortholog leading-edge membership; all candidates, not a formal replication test.')
 save_panel(p,paste0('FigS6A_all_candidates_page',pg),z,8, max(5, .24*nrow(aa)+2.5))
}
write_result(a,'FigS6A_complete_candidate_inventory')
# b: recurrence thresholds use maximum same-pathway model count per unique pair.
z <- bind_rows(lapply(1:5,function(k)tibble(Min_models=k,Orthologs=sum(a$Max_same_path_models>=k))))
p <- ggplot(z,aes(factor(Min_models),Orthologs))+geom_col(fill=TEAL,width=.7)+geom_text(aes(label=Orthologs),vjust=-.35)+scale_y_continuous(expand=expansion(mult=c(0,.15)))+base_theme+labs(x='Minimum same-pathway human models',y='Unique human–mouse orthologs')
save_panel(p,'FigS6B_recurrence_threshold',z,6.5,4.5)
# c: orthology mapping coverage, unique genes and all memberships separately.
z <- read_input(paste0(pre,'orthology_coverage.csv'),'Fig6B') %>% pivot_longer(c(Membership_fraction,Unique_fraction),names_to='Measure',values_to='Fraction')
p <- ggplot(z,aes(Species,Fraction,fill=Measure))+geom_col(position=position_dodge(.8),width=.7)+scale_y_continuous(labels=label_percent(),limits=c(0,1))+scale_fill_manual(values=c(Membership_fraction=GREY,Unique_fraction=TEAL),labels=c('Leading-edge memberships','Unique leading-edge genes'))+base_theme+labs(x=NULL,y='Mapped fraction',fill=NULL)
save_panel(p,'FigS6C_orthology_coverage',z,7,4.5)
# d: pathway-specific counts, distinct gene–pathway pairs (not unique genes).
z <- mutate(pairs,Support=ifelse(flag(Recurrent),'At least 3 models','Below threshold')) %>% count(Display,Support,name='Pairs')
p <- ggplot(z,aes(Display,Pairs,fill=Support))+geom_col()+coord_flip()+scale_fill_manual(values=c('At least 3 models'=TEAL,'Below threshold'=GREY))+base_theme+labs(x=NULL,y='Gene–pathway associations',fill=NULL)
save_panel(p,'FigS6D_gene_pathway_memberships',z,8,4.5)
# e: use exactly the originally audited latest treatment comparisons (not select by significance).
d <- fgsea_data(); h <- read_input(paste0(pre,'human_pathway_audit.csv'),'Fig6B'); m <- read_input(paste0(pre,'mouse_pathway_audit.csv'),'Fig6B')
ids <- distinct(bind_rows(dplyr::select(h,Comparison),dplyr::select(m,Comparison)))
meta <- comparison_meta(); paths <- c(CORE,'Global Translation')
z <- expand_grid(Comparison=ids$Comparison,Pathway_label=paths) %>% left_join(dplyr::select(d,Comparison,Pathway_label,NES,padj_module,padj_all_GMT),by=c('Comparison','Pathway_label')) %>% left_join(dplyr::select(meta,Comparison,Model,Species,Label),by='Comparison') %>% mutate(Contrast=paste(Model,Label,sep=' | '),Pathway=factor(Pathway_label,levels=rev(paths)),Mark=case_when(padj_all_GMT<.05~'**',padj_all_GMT<FDR~'*',TRUE~''))
p <- ggplot(z,aes(Contrast,Pathway,fill=NES))+geom_tile(colour='grey90')+geom_text(aes(label=Mark),size=3.5)+nes_scale(z$NES)+base_theme+theme(axis.text.x=element_text(angle=60,hjust=1,size=9))+labs(x=NULL,y=NULL,caption='Latest audited treatment-control contrasts; whole-library BH q < 0.25 (*), q < 0.05 (**).')
save_panel(p,'FigS6E_whole_library_cross_species',z,12,6)
write_result(z %>% group_by(Species,Pathway_label) %>% summarise(Planned=n(),Available=sum(is.finite(NES)),Negative_q005=sum(NES<0&padj_all_GMT<.05,na.rm=TRUE),.groups='drop'),'FigS6E_summary')
# f: individual components underlying the original MITRA composite and ER contrast.
# Use the unique Comparison ID as the plotting key; display labels may repeat
# across models (e.g., AU565 and OE19 at PZ 10nM 24h / DMSO 6h).
x <- read_input('Fig6C_MITRA_ER_divergence_all_contrast_scores.csv','Fig6C')
cols <- c(tolower(CORE),'upr mt/er: target-gene: upr er')
stopifnot(!anyNA(x$Comparison), !anyDuplicated(x$Comparison))
contrast_order <- x$Comparison
contrast_labels <- setNames(
  paste(x$Model, x$Display_contrast, sep = " | "),
  contrast_order
)

z <- x %>%
  dplyr::select(Comparison, Model, Display_contrast, Species, all_of(cols)) %>%
  pivot_longer(all_of(cols), names_to = 'Component', values_to = 'NES') %>%
  mutate(
    Component = factor(Component, levels = rev(cols),
                       labels = rev(c(unname(CORE_LABEL),'ER UPR targets'))),
    Contrast = factor(Comparison, levels = contrast_order),
    Plot_label = unname(contrast_labels[Comparison])
  )

# One heatmap cell per comparison and component, including missing NES values.
stopifnot(
  nrow(z) == nrow(x) * length(cols),
  !anyDuplicated(z[c('Comparison','Component')]),
  nlevels(z$Contrast) == nrow(x)
)

p <- ggplot(z,aes(Contrast,Component,fill=NES)) +
  geom_tile(colour='grey90') +
  geom_text(aes(label=ifelse(is.finite(NES),sprintf('%.2f',NES),'')),size=3) +
  scale_x_discrete(breaks=contrast_order, labels=contrast_labels, drop=FALSE) +
  nes_scale(z$NES) + base_theme +
  theme(axis.text.x=element_text(angle=60,hjust=1,size=9)) +
  labs(x=NULL,y=NULL,caption='Original component NES values; descriptive comparison, not a pooled effect size.')

save_panel(p,'FigS6F_individual_MITRA_ER_NES',z,14,6.5)
finish_figure()
