# Run from the project root, or set EXON20_ROOT to its absolute path.
root <- normalizePath(Sys.getenv("EXON20_ROOT",unset=getwd()),mustWork=TRUE)
source(file.path(root,"utils","01-supplementary-helpers.R"),local=TRUE)
start_figure("FigS2")
# S2 | Respiratory chain and metabolic coordination.
cor_panel(read_input('Fig2C_OXPHOS_FAO_correlations.csv','Fig2C'),'FigS2A_OXPHOS_FAO_group_centering')
replication_panel(read_input('Fig2D_replication_sensitivity_summary.csv','Fig2D'),'FigS2B_respiratory_replication_sensitivity')
q_panel(read_input('Fig2D_gene_replicability_ALL.csv','Fig2D'),'FigS2C_respiratory_BY_BH','Q_replication_BY','Q_replication_BH','Gene')
treatment_cor_panel(read_input('Fig2C_treatment_specific_correlations.csv','Fig2C'),'FigS2D_treatment_specific_OXPHOS_FAO')
coverage_panel(read_input('Fig2D_complex_selection_summary.csv','Fig2D'),'FigS2E_respiratory_testing_coverage','Complex')
finish_figure()
