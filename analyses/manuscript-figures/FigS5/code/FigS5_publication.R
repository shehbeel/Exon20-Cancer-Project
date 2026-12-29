# Run from the project root, or set EXON20_ROOT to its absolute path.
root <- normalizePath(Sys.getenv("EXON20_ROOT",unset=getwd()),mustWork=TRUE)
source(file.path(root,"utils","01-supplementary-helpers.R"),local=TRUE)
start_figure("FigS5")
# S5 | Complete immune composition and combination-associated gene tests.
# a: existing all-ten-population panel. No new deconvolution or renormalization.
z <- read_input('FigS5_cell_fractions_ALL_data.csv','FigS5',optional=TRUE)
if(is.null(z)) z <- read_input('FigS5_cell_fractions_ALL_data.csv','Fig5D',optional=TRUE)
if(is.null(z)) z <- read_input('mouse_cell_fractions.csv',required=c('Sample_id','Group','Cell_type','Fraction'))
cells <- c('Macrophages','Monocytes','Neutrophils','Dendritic Cells','CD8 T Cells','CD4 T Cells','NK Cells','B Cells','Eosinophils','Mast Cells')
key <- function(x) tolower(gsub('[^A-Za-z0-9]','',x)); z$Cell_type <- cells[match(key(z$Cell_type),key(cells))]
z <- filter(z,Group%in%names(GROUPS)[1:4]) %>% mutate(Group=group_label(Group),Cell_type=factor(Cell_type,levels=cells))
stopifnot(!anyNA(z$Cell_type),all(is.finite(z$Fraction)),all(z$Fraction>=0&z$Fraction<=1),!anyDuplicated(z[c('Sample_id','Cell_type')]))
qc <- z %>% group_by(Sample_id) %>% summarise(N=n(),Sum=sum(Fraction),.groups='drop'); stopifnot(all(qc$N==10),all(abs(qc$Sum-1)<1e-4))
step <- if(max(z$Fraction)>.25) .10 else .05; ymax <- min(1,max(step,ceiling((max(z$Fraction)+.015)/step)*step))
p <- ggplot(z,aes(Group,Fraction,colour=Group))+geom_point(position=position_jitter(width=.115,height=0,seed=42),size=2.5)+stat_summary(fun=mean,geom='crossbar',width=.45,colour='#20252A',linewidth=.5)+facet_wrap(~Cell_type,ncol=5)+scale_colour_manual(values=GROUPS)+scale_y_continuous(labels=label_percent(accuracy=1),limits=c(0,ymax))+base_theme+theme(legend.position='none',strip.text=element_text(size=10),axis.text.x=element_text(size=8),axis.text.y=element_text(size=9))+labs(x=NULL,y='Relative immune fraction',caption='seq-ImmuCC LLSR; fractions relative to all ten modeled immune populations. Points, tumors; bars, means.')
reuse_panel('FigS5_cell_fractions_ALL','Fig5D',p,z,11,4.5); write_result(qc,'FigS5A_fraction_QC')
# b/c: effect sizes only, in percentage points. These are not tests.
z <- read_input('Fig5D_cell_fractions_refined_descriptive_contrasts_ALL.csv','Fig5D') %>% pivot_longer(starts_with('Combo_minus_'),names_to='Contrast',values_to='Difference_pp') %>% mutate(Contrast=sub('_pp$','',sub('Combo_minus_','Combination vs ',Contrast)),Direction=ifelse(Difference_pp>=0,'Higher','Lower'))
make_delta <- function(z,id,w){p<-ggplot(z,aes(Cell_type,Difference_pp,fill=Direction))+geom_hline(yintercept=0,colour='grey60')+geom_col()+coord_flip()+facet_wrap(~Contrast)+scale_fill_manual(values=c(Higher=PURPLE,Lower=TEAL))+base_theme+labs(x=NULL,y='Mean difference (percentage points)',fill=NULL,caption='Descriptive relative immune composition; no inferential significance implied.'); save_panel(p,id,z,w,5.5)}
make_delta(filter(z,Contrast=='Combination vs Vehicle'),'FigS5B_combo_vehicle_immune_differences',7.5)
make_delta(filter(z,Contrast!='Combination vs Vehicle'),'FigS5C_combo_monotherapy_immune_differences',11)
# d: leading-edge support in one or both direct contrasts; not gene significance.
g <- read_input('Fig5C_horizontal_gene_tests_ALL.csv','Fig5C')
z <- count(g,Biology,LE_contrasts,name='Genes') %>% complete(Biology,LE_contrasts=0:2,fill=list(Genes=0)) %>% mutate(LE_contrasts=factor(LE_contrasts,levels=0:2))
p <- ggplot(z,aes(Biology,Genes,fill=LE_contrasts))+geom_col()+coord_flip()+scale_fill_manual(values=c('0'=GREY,'1'=TEAL,'2'=PURPLE))+base_theme+labs(x=NULL,y='Candidate genes',fill='Direct contrasts',caption='Sign-consistent leading-edge membership; pathway q < 0.25. Not gene-level significance.')
save_panel(p,'FigS5D_nucleic_acid_leading_edge',z,8,5)
q_panel(g,'FigS5E_combination_gene_BY_BH','Q_BY','Q_BH','Symbol')
write_result(g,'FigS5E_complete_directional_gene_tests')
finish_figure()
