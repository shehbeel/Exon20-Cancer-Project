# DESeq2: GSE188446 (mouse) and GSE181673 (human)
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})
source(file.path(Sys.getenv('EXON20_ROOT',unset=getwd()),'utils','exon20_config.R'))
results_dir <- file.path(de_dir,'results')
plots_dir <- file.path(de_dir,'plots')

read_dataset <- function(accession, species) {
  mouse <- species == 'Mouse'
  ext <- if (mouse) 'txt' else 'csv'
  read_input <- function(suffix) {
    f <- input_file(paste0(accession,'_',suffix,'.',ext))
    readr::read_delim(f, delim=if(mouse) '\t' else ',',
                      name_repair='unique', show_col_types=FALSE,
                      comment='', trim_ws=TRUE)
  }
  meta <- read_input('meta')
  raw <- read_input('counts')
  stopifnot(names(raw)[1] == if(mouse) '#GENE' else 'Geneid')
  ids <- trimws(as.character(raw[[1]]))
  if (anyNA(ids) || any(ids=='') || anyDuplicated(ids)) stop('Invalid gene IDs')
  if (!all(vapply(raw[-1],is.numeric,logical(1)))) stop('Non-numeric counts')
  mat <- as.matrix(raw[-1]); rownames(mat) <- ids
  if (any(!is.finite(mat)) || any(mat < 0) || any(mat != round(mat)))
    stop('DESeq2 requires nonnegative integer raw counts')
  meta$Sample_id <- as.character(meta[[if(mouse) 'Sample' else 'Sample_ID']])
  stopifnot(!anyNA(meta$Sample_id), !anyDuplicated(meta$Sample_id),
            !anyDuplicated(colnames(mat)), setequal(meta$Sample_id,colnames(mat)))
  mat <- mat[,meta$Sample_id,drop=FALSE]
  if(mouse) {
    meta$Model <- 'HER2-YVMA-GEMM'
    meta$Group <- as.character(meta$Treatment)
  } else {
    stopifnot(all(meta$Organism == 'Homo sapiens'))
    meta$Model <- sub('_.*$','',meta$Treatment)
    meta$Group <- sub('^[^_]+_','',meta$Treatment)
    stopifnot(all(grepl('_[0-9.]+h$',meta$Group)))
  }
  meta$Species <- species; meta$Dataset <- accession
  stopifnot(!anyNA(meta$Group),!anyNA(meta$Model),all(nzchar(meta$Group)),all(nzchar(meta$Model)))
  list(meta=meta, counts=mat)
}

# Contrasts: numerator minus denominator (positive LFC = numerator higher).
# Mouse: all ten unique pairwise comparisons, with biologically useful direction.
mouse_plan <- function() {
  tribble(~Numerator,~Denominator,~Contrast_type,
          'TAK','Vehicle','Treatment_vs_control',
          'TDM1','Vehicle','Treatment_vs_control',
          'Combo','Vehicle','Treatment_vs_control',
          'Resistance','Vehicle','Resistance_vs_control',
          'Resistance','TAK','Resistance_vs_response',
          'Combo','TAK','Combination_vs_single',
          'Combo','TDM1','Combination_vs_single',
          'TAK','TDM1','Drug_vs_drug',
          'Resistance','TDM1','Exploratory_cross_state',
          'Resistance','Combo','Exploratory_cross_state')
}
# Human: observed controls only; compare within model, never across models.
# Control mismatches are explicitly labeled; time comparisons are not treatment-by-time interactions.
human_plan <- function(groups) {
  ctrl <- groups[grepl('^(DMSO|Natrosol)_',groups)]
  stopifnot(length(ctrl)==1L)
  drugs <- setdiff(groups,ctrl)
  time <- function(x) as.numeric(sub('^.*_([0-9.]+)h$','\\1',x))
  drug <- function(x) sub('_.*$','',x)
  baseline <- tibble(Numerator=drugs,Denominator=ctrl,
                     Contrast_type=dplyr::if_else(time(drugs)==time(ctrl),'Treatment_vs_control_matched',
                                                  'Treatment_vs_control_unmatched_time'))
  a <- drugs[grepl('^BI-',drugs)]; b <- drugs[grepl('^Poziotinib_',drugs)]
  head_to_head <- expand_grid(Numerator=a,Denominator=b) %>%
    dplyr::filter(time(Numerator)==time(Denominator)) %>%
    dplyr::mutate(Contrast_type='Drug_vs_drug_matched_time')
  temporal <- map_dfr(split(drugs,drug(drugs)),function(g) {
    g <- g[order(time(g))]
    if(length(g)<2) return(tibble(Numerator=character(),Denominator=character(),Contrast_type=character()))
    tibble(Numerator=g[-1],Denominator=g[-length(g)],Contrast_type='Within_drug_adjacent_time')
  })
  dplyr::bind_rows(baseline,head_to_head,temporal)
}

# Preserve original Ensembl IDs in DE; annotate once for all human models.
# Ambiguous Ensembl-to-symbol mappings are left NA rather than guessed.
annotate_human <- function(ids) {
  ens <- sub('\\.[0-9]+$','',ids)
  db <- org.Hs.eg.db::org.Hs.eg.db
  valid <- intersect(unique(ens),AnnotationDbi::keys(db,keytype='ENSEMBL'))
  mapped <- AnnotationDbi::mapIds(db,keys=valid,column='SYMBOL',keytype='ENSEMBL',
                                  multiVals=function(x) { x <- unique(x[!is.na(x) & nzchar(x)]); if(length(x)==1L) x else NA_character_ })
  unname(mapped[ens])
}

run_dataset <- function(accession,species) {
  dat <- read_dataset(accession,species)
  meta <- dat$meta; mat <- dat$counts
  symbols <- if(species=='Human') annotate_human(rownames(mat)) else rownames(mat)
  symbol_map <- setNames(symbols,rownames(mat))
  write_csv(tibble(GeneID=rownames(mat),Gene=symbols),file.path(results_dir,paste0(accession,'_gene_mapping.csv')))
  write_csv(meta,file.path(results_dir,paste0(accession,'_sample_metadata.csv')))
  write_csv(meta %>% dplyr::count(Model,Group,name='n'),file.path(results_dir,paste0(accession,'_group_sizes.csv')))
  manifests <- list(); summaries <- list()
  for(model in unique(meta$Model)) {
    message('Fitting ',accession,' / ',model)
    md <- as.data.frame(meta[meta$Model==model,]); rownames(md) <- md$Sample_id
    md$Group <- factor(md$Group)
    control <- if(species=='Mouse') 'Vehicle' else grep('^(DMSO|Natrosol)_',levels(md$Group),value=TRUE)
    stopifnot(length(control)==1L,all(table(md$Group)>=2))
    md$Group <- relevel(md$Group,ref=control)
    cm <- mat[,md$Sample_id,drop=FALSE]
    # Template: sum >=10, applied within each separately fitted model.
    cm <- cm[rowSums(cm)>=10,,drop=FALSE]
    stopifnot(identical(colnames(cm),rownames(md)),nrow(cm)>0)
    dds <- DESeqDataSetFromMatrix(countData=round(cm),colData=md,design=~Group)
    dds <- DESeq(dds)
    stem <- safe_name(paste(accession,model,sep='_'))
    saveRDS(dds,file.path(results_dir,paste0(stem,'_DESeq2.rds')))
    qc <- tibble(Sample_id=colnames(dds), Group=as.character(dds$Group),
                 Library_size=colSums(mat[,colnames(dds),drop=FALSE]),
                 Size_factor=sizeFactors(dds))
    write_csv(qc,file.path(results_dir,paste0(stem,'_QC.csv')))
    vs <- varianceStabilizingTransformation(dds,blind=FALSE)
    pca <- plotPCA(vs,intgroup='Group',returnData=TRUE)
    pv <- round(100*attr(pca,'percentVar'))
    p <- ggplot(pca,aes(PC1,PC2,color=Group))+geom_point(size=3)+theme_bw()+
      labs(title=paste(accession,model),x=paste0('PC1: ',pv[1],'%'),y=paste0('PC2: ',pv[2],'%'))
    ggsave(file.path(plots_dir,paste0(stem,'_PCA.pdf')),p,width=10,height=6)
    plan <- if(species=='Mouse') mouse_plan() else human_plan(levels(md$Group))
    stopifnot(all(c(plan$Numerator,plan$Denominator)%in%levels(md$Group)))
    for(i in seq_len(nrow(plan))) {
      num <- plan$Numerator[i]; den <- plan$Denominator[i]; type <- plan$Contrast_type[i]
      comp <- safe_name(paste(stem,num,'vs',den,sep='_'))
      res <- DESeq2::results(dds,contrast=c('Group',num,den),alpha=FDR_DE)
      df <- as.data.frame(res) %>% rownames_to_column('GeneID') %>%
        dplyr::mutate(Gene=unname(symbol_map[GeneID]),.after=GeneID) %>% dplyr::arrange(dplyr::desc(log2FoldChange))
      # All genes retained, including NA padj; never pass a DEG-only table to fgsea.
      filename <- paste0(comp,'_DE_genes.csv')
      write_csv(df,file.path(results_dir,filename))
      manifests[[comp]] <- tibble(Dataset=accession,Species=species,Model=model,Comparison=comp,
                                  Numerator=num,Denominator=den,Contrast_type=type,N_num=sum(md$Group==num),
                                  N_den=sum(md$Group==den),DE_file=filename)
      summaries[[comp]] <- tibble(Comparison=comp,Genes_tested=nrow(df),
                                  Genes_with_padj=sum(!is.na(df$padj)),Mapped_symbols=sum(!is.na(df$Gene)),
                                  Up_FDR_001=sum(df$padj<FDR_DE & df$log2FoldChange>0,na.rm=TRUE),
                                  Down_FDR_001=sum(df$padj<FDR_DE & df$log2FoldChange<0,na.rm=TRUE))
      # Volcano: FDR on y axis, matching the uploaded DE template; label top 10 significant genes.
      plot_df <- df %>% dplyr::filter(is.finite(log2FoldChange),is.finite(padj)) %>%
        dplyr::mutate(y=-log10(pmax(padj,.Machine$double.xmin)),
                      Direction=dplyr::case_when(padj<FDR_DE & log2FoldChange>0~'Up',
                                                 padj<FDR_DE & log2FoldChange<0~'Down',TRUE~'NS'),
                      Label=dplyr::coalesce(Gene,GeneID))
      label_df <- plot_df %>% dplyr::filter(Direction!='NS') %>% dplyr::slice_min(padj,n=10,with_ties=FALSE)
      p <- ggplot(plot_df,aes(log2FoldChange,y,color=Direction))+geom_point(size=0.8,alpha=0.65)+
        geom_hline(yintercept=-log10(FDR_DE),linetype='dashed')+geom_vline(xintercept=0,linewidth=0.3)+
        ggrepel::geom_text_repel(data=label_df,aes(label=Label),size=3,seed=SEED,show.legend=FALSE)+
        scale_color_manual(values=c(Up='firebrick3',Down='navy',NS='grey70'))+theme_bw()+
        labs(title=paste(accession,model),subtitle=paste(num,'vs',den),x='log2 fold change',y='-log10 adjusted p-value')
      ggsave(file.path(plots_dir,paste0(comp,'_volcano.pdf')),p,width=9,height=6)
    }
  }
  list(manifest=dplyr::bind_rows(manifests),summary=dplyr::bind_rows(summaries))
}

mouse <- run_dataset('GSE188446','Mouse')
human <- run_dataset('GSE181673','Human')
manifest <- dplyr::bind_rows(mouse$manifest,human$manifest)
stopifnot(!anyDuplicated(manifest$Comparison))
write_csv(manifest,file.path(results_dir,'ALL_COMPARISONS_manifest.csv'))
write_csv(dplyr::left_join(manifest,dplyr::bind_rows(mouse$summary,human$summary),by='Comparison'),
          file.path(results_dir,'ALL_COMPARISONS_DE_summary.csv'))
writeLines(capture.output(sessionInfo()),file.path(results_dir,'DE_sessionInfo.txt'))
message('DE complete: ',nrow(manifest),' comparisons')
