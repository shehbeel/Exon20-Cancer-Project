# Conserved mitochondrial–cytosolic translational remodeling distinguishes therapeutic response states in HER2-driven cancers

**Exon20-Cancer-Project** · Reproducible transcriptomic analysis and manuscript figure code

Shehbeel Arif, Gabriella P. Nutter and Afshin Beheshti

## Overview

This project investigates conserved and context-dependent transcriptional responses to HER2-targeted therapies across human and murine cancer models. We integrate publicly available bulk RNA-sequencing datasets to characterize mitochondrial bioenergetics, mitochondrial and cytosolic translation, mitochondrial protein import, cellular stress responses and immune remodeling during HER2 inhibition, acquired resistance and combination treatment.

We define **mitochondrial–cytosolic translational remodeling (MITRA)** as an operational transcriptional program encompassing oxidative phosphorylation (OXPHOS), mitochondrial ribosomal machinery, cytosolic ribosome biogenesis and mitochondrial protein import. The analysis combines model-specific differential expression, preranked gene set enrichment, directional gene-level replicability testing, sample-level expression scoring, immune-cell deconvolution and cross-species ortholog analysis.

### Principal findings

- HER2 inhibition is associated with recurrent negative enrichment of mitochondrial and biosynthetic transcriptional programs across human and mouse models.
- Mitochondrial–cytosolic translation scores remain positively associated after removal of treatment-group mean differences across all five human models.
- Directional replicability analysis identifies 52 genes across the translation and protein import modules; cross-species leading-edge analysis identifies 81 recurrent human–mouse ortholog candidates.
- Acquired mobocertinib resistance exhibits persistent MITRA suppression alongside enrichment of ER proteostasis and proliferative programs.
- Combined mobocertinib and trastuzumab emtansine treatment exhibits comparator-dependent nucleic-acid sensing and immune-remodeling responses.

These findings describe transcriptional associations rather than experimentally established causal mechanisms or therapeutic dependencies.

## Data availability

The analysis uses 97 RNA-sequencing profiles (83 human-model samples and 14 murine tumor samples) across six experimental models and 50 planned differential expression contrasts.

| GEO accession | Experimental system | Samples | Main treatment contexts |
| --- | --- | ---: | --- |
| [GSE181673](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181673) | NCI-H2170-YVMA, NCI-H1781, AU565, OE19 and CTG-2534 | 83 | BI-1622, BI-4142, poziotinib and available vehicle controls |
| [GSE188446](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188446) | HER2 exon 20 YVMA insertion genetically engineered mouse model (GEMM) | 14 | Vehicle, mobocertinib (TAK), trastuzumab emtansine (T-DM1), combination and acquired resistance |

The original sequencing records and study metadata are accessible through the GEO accession pages. The pipeline starts from integer gene-count matrices and curated sample metadata; it does not perform FASTQ alignment or read quantification. Use the exact input snapshots, annotations and gene-set libraries associated with the manuscript release.

## Repository structure

The following layout combines the upstream analysis scripts, main figure scripts and supplementary figure scripts. Generated outputs and large inputs may need to be restored separately.

```text
Exon20-Cancer-Project/
├── README.md
├── data/
│   ├── GSE181673/                        # counts and metadata
│   ├── GSE188446/                        # counts and metadata
│   ├── genesets/                         # GMTs and ortholog mapping
│   ├── validation/                       # immune-cell estimates and QC
│   └── supplementary-inputs/            # optional frozen results snapshot
├── utils/
│   ├── exon20_config.R                   # upstream analysis configuration
│   ├── 00-figure-helpers.R                # main figure utilities
│   ├── 01-supplementary-helpers.R         # supplementary figure utilities
│   └── human-mouse-ortholog-mgi.R         # optional mapping utility
└── analyses/
    ├── de-analysis/
    │   ├── code/01-DE-Analysis.R
    │   ├── plots/
    │   └── results/
    ├── fgsea/
    │   ├── code/02-fgsea-All-Pathways-with-Iron-v2.R
    │   ├── plots/
    │   └── results/
    │       └── ranked_genes/
    └── manuscript-figures/
        ├── check_scripts.R
        ├── run_all.R
        ├── run_supplementary.R
        ├── Fig1B/ ... Fig6C/              # main computational panels
        ├── FigS1/ ... FigS6/              # supplementary figures
        └── [each figure directory]/
            ├── code/
            ├── plots/
            └── results/
```

Figure 1a (study design) and Figure 6d (working model) are conceptual schematics, not outputs of the computational plotting pipeline. The original immune deconvolution script `Fig5D_mouse_deconvolution.R` is a separate upstream analysis; retain it with the project (for example, in `analyses/manuscript-figures/Fig5D/code/`).

## Installation

The analysis was developed using **R 4.5.2 (2025-10-31)** and Bioconductor 3.22. The principal package versions from the analysis environment are listed below; use the original session information for exact runtime dependencies.

| Package | Version |
| --- | --- |
| DESeq2 | 1.50.2 |
| fgsea | 1.36.2 |
| AnnotationDbi | 1.72.0 |
| org.Hs.eg.db | 3.22.0 |
| BiocParallel | 1.44.0 |
| SummarizedExperiment | 1.40.0 |
| immunedeconv | 2.1.4 |
| tidyverse | 2.0.0 |
| ggplot2 | 4.0.1 |
| dplyr | 1.2.0 |
| tidyr | 1.3.2 |
| readr | 2.1.6 |
| scales | 1.4.0 |
| ggrepel | 0.9.6 |
| patchwork | 1.3.2 |

Install the required packages from an R session using a compatible R/Bioconductor release:

```r
install.packages(c("BiocManager", "remotes", "tidyverse", "ggrepel",
                   "patchwork", "scales", "magrittr"))
BiocManager::install(version = "3.22")
BiocManager::install(c("DESeq2", "fgsea", "AnnotationDbi", "org.Hs.eg.db",
                       "BiocParallel", "SummarizedExperiment"))

# Required only when regenerating immune deconvolution estimates.
remotes::install_github("omnideconv/immunedeconv")
```

The installation commands install compatible available versions, not a version-locked environment. For exact reproduction, restore the manuscript's recorded package versions (including the immune deconvolution implementation and reference signature). Optional mMCP-counter analyses require `mMCPcounter` and should not be interpreted as part of the primary analysis unless separately completed and documented.

## Input preparation

Place the following files under `data/` or the corresponding accession subdirectories. The upstream configuration locates inputs by exact basename and rejects ambiguous duplicate files.

| Input | Expected format |
| --- | --- |
| `GSE181673_counts.csv` | Integer count matrix; first column `Geneid` |
| `GSE181673_meta.csv` | Sample metadata including `Sample_ID`, `Organism`, `Treatment` |
| `GSE188446_counts.txt` | Tab-delimited integer count matrix; first column `#GENE` |
| `GSE188446_meta.txt` | Tab-delimited sample metadata including `Sample`, `Treatment` |

Place the original gene-set files under `data/genesets/`:

```text
24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt
24_11.27_MT-SpaceBio_Pathways_Ms_Recent.gmt
PD2_Hm.gmt
PD2_Mm.gmt
human_mouse_one_to_one_orthologs_mgi.csv
```

The PD2 libraries contribute the four curated iron/heme pathways. Figure 4e additionally requires the original **mouse Hallmark GMT** (record its release and source). If multiple compatible Hallmark files exist, set `HALLMARK_GMT` explicitly in the Figure 4E script. Retain the original one-to-one orthology snapshot from [Mouse Genome Informatics (MGI)](https://www.informatics.jax.org/), rather than regenerating it from a changing database. Gene-set provenance and redistribution conditions should accompany the input libraries.

## Reproduce the analysis

Run commands from the repository root. For execution from another directory, set `EXON20_ROOT` to the absolute repository path. The following commands assume the scripts are installed under the filenames in the repository layout above.

### 1. Differential expression

```bash
Rscript analyses/de-analysis/code/01-DE-Analysis.R
```

Six independent DESeq2 models use the design `~ Group` and retain genes with a total count of at least 10 within each model. Human Ensembl identifiers are retained for differential expression and mapped to gene symbols for downstream ranking. The 50 planned contrasts comprise 40 human and 10 murine comparisons. Outputs include full gene-level statistics, gene mappings, DESeq2 objects, the comparison manifest, DE summaries and quality-control plots.

### 2. Preranked gene set enrichment

```bash
Rscript analyses/fgsea/code/02-fgsea-All-Pathways-with-Iron-v2.R
```

Enrichment uses finite, unshrunk DESeq2 Wald statistics and species-specific gene sets. Gene symbols are collapsed deterministically for ranking. `fgseaMultilevel` is run with seed 42, `eps = 0`, serial execution and matched gene-set sizes of 1–500. Sets with fewer than ten matched genes are flagged.

| Setting | Primary analysis |
| --- | --- |
| DE significance | BH-adjusted q < 0.01 |
| Exploratory pathway enrichment | Module-adjusted q < 0.25 |
| More stringent pathway enrichment | q < 0.05 |
| Gene-level replicability/concordance | BY-adjusted q < 0.05 |
| Human replication criterion | At least three of five models |

The combined enrichment export includes module-specific, whole-library (within contrast) and global BH-adjusted P values, leading-edge genes and matched gene-set coverage.

**Handoff to figure scripts:** the upstream enrichment script writes `ALL_COMPARISONS_fgsea_ALL.csv`, whereas the plotting helpers expect `ALL_fgsea_merged_results.csv`. Use the frozen manuscript merge when reproducing published figures. For a fresh upstream run, the following prepares the plotting input from the combined export without concatenating overlapping per-module files:

```r
fg <- "analyses/fgsea/results"
x <- readr::read_csv(file.path(fg, "ALL_COMPARISONS_fgsea_ALL.csv"),
                     show_col_types = FALSE)
stopifnot(!anyDuplicated(x[c("Comparison", "pathway")]))
x$Source_file <- paste0(x$Comparison, "_fgsea_ALL.csv")
readr::write_csv(x, file.path(fg, "ALL_fgsea_merged_results.csv"))
```

Do not overwrite the frozen manuscript result snapshot when performing a sensitivity analysis or updating input databases.

### 3. Immune-cell deconvolution (if regenerating inputs)

The standalone `Fig5D_mouse_deconvolution.R` script estimates relative composition of ten mouse immune-cell populations using seq-ImmuCC linear least-squares regression through `immunedeconv`. It uses count-derived expression, not NES or variance-stabilized expression. If placed in the suggested location above, run:

```bash
Rscript analyses/manuscript-figures/Fig5D/code/Fig5D_mouse_deconvolution.R
```

Review `data/validation/Fig5D_deconvolution_audit/` and retain the resulting `data/validation/mouse_cell_fractions.csv`. The main Figure 5D plotting script reads this table; it does not rerun deconvolution. If the original estimates are already available, this step can be skipped. Optional mMCP-counter scores are not immune fractions.

### 4. Main figures

The main figure scripts require the merged fgsea table, ranked gene lists, DESeq2 objects, gene mappings, original GMT files and relevant panel-specific inputs. For exact reproduction, restore these from the same manuscript data release.

```bash
# Parse/check the available figure scripts and dependencies.
Rscript analyses/manuscript-figures/check_scripts.R

# Generate main computational panels.
Rscript analyses/manuscript-figures/run_all.R

# Example: regenerate one panel.
Rscript analyses/manuscript-figures/Fig3B/code/Fig3B_publication.R
```

Figure 2E depends on the selection summary exported by Figure 2D. Figure 6B uses the MGI implementation (`Fig6B_publication_MGI.R`) by default; an alternative mapping implementation is provided separately and is not the manuscript default.

| Main figure | Analysis |
| --- | --- |
| Figure 1 | Experimental design, module-wise enrichment fractions and global transcriptomic landscape |
| Figure 2 | Respiratory chain remodeling, OXPHOS–FAO coordination and gene-level replicability |
| Figure 3 | MITRA pathway enrichment, replicable genes, transcriptional coordination and temporal scores |
| Figure 4 | Acquired resistance, compartment-specific stress, ER proteostasis and proliferation |
| Figure 5 | Combination treatment, nucleic-acid sensing, immune and tissue remodeling |
| Figure 6 | Cross-species alignment, recurrent orthologs, MITRA–ER divergence and working model |

**Figure 5 panel mapping:** the `Fig5C` gene-level nucleic-acid sensing script produces manuscript Fig. 5b, while the `Fig5B` immune/tissue pathway script produces manuscript Fig. 5c. Retain the published panel lettering when assembling figures and Source Data.

### 5. Supplementary figures

Each supplementary figure has its own `code/`, `plots/` and `results/` directory. These scripts primarily reuse main-analysis CSVs rather than rerunning the primary statistical analyses.

```bash
Rscript analyses/manuscript-figures/run_supplementary.R

# Example: regenerate Supplementary Figure 3 only.
Rscript analyses/manuscript-figures/FigS3/code/FigS3_publication.R
```

For snapshot-based reproduction, extract the archived results into `data/supplementary-inputs/results/` or set `EXON20_SUPP_INPUTS` to the absolute path of the extracted results directory. When available, the snapshot takes precedence over live outputs. Set `EXON20_REUSE_PDF=0` to redraw reusable supplementary plots from their numerical exports rather than copying existing PDFs.

| Supplementary figure | Analysis |
| --- | --- |
| S1 | Global transcriptomic landscape, quality control and FDR sensitivity |
| S2 | Respiratory gene-testing coverage, replication sensitivity and metabolic correlations |
| S3 | MITRA replication sensitivity, group-centered correlations, matched controls and signature coverage |
| S4 | Resistance-associated MITRA–ER divergence, gene-level tests and signature-overlap sensitivity |
| S5 | Complete immune-cell estimates, group differences and nucleic-acid sensing gene tests |
| S6 | Ortholog recurrence, mapping coverage, cross-species enrichment and individual NES components |

The group-score plot `FigS4_program_scores_by_group.pdf` corresponds to Supplementary Fig. 4b, and `FigS5_cell_fractions_ALL.pdf` corresponds to Supplementary Fig. 5a. The corrected shared coverage helper explicitly aligns Tested/Selected legend labels with their colors (S2E and S3D); the corrected S6F script uses unique comparison IDs to prevent AU565 and OE19 poziotinib columns from overlapping. Use these corrected versions in the manuscript release.

**Optional gene-set size sensitivity:** Supplementary Fig. 1g recalculates BH adjustment after restricting existing tests by matched gene-set size. It is not a new enrichment run. The separate optional script below performs genuine fgsea reruns at minimum matched sizes of 10 and 15 using the original ranks and GMT files. These reruns are not part of the current supplementary figure set.

```bash
Rscript analyses/manuscript-figures/FigS1/code/FigS1_optional_fgsea_min_size.R
```

## Outputs and reproducibility

The pipeline exports vector PDF panels, underlying numerical CSVs, statistical summaries, coverage audits and session information. Supplementary figure scripts additionally record input paths and MD5 hashes. Main and supplementary panels are assembled separately into the manuscript and Supplementary Information; the batch runners do not generate the final journal layouts.

Key numerical outputs include:

- `ALL_COMPARISONS_manifest.csv` and `ALL_COMPARISONS_DE_summary.csv`
- `ALL_fgsea_merged_results.csv` and the pathway coverage and rank QC tables
- `Fig2D_gene_replicability_ALL.csv` and `Fig3B_gene_replicability_ALL.csv`
- `Fig4C_ER_selection_summary.csv` and `Fig5C_horizontal_selection_summary.csv`
- `Fig6B` MGI candidate, gene–pathway association and mapping-coverage tables
- `Fig6C_MITRA_ER_divergence_all_contrast_scores.csv`

For manuscript reproducibility, archive the exact input counts and metadata (as permitted), full DE and ranked-gene outputs, curated libraries, frozen orthology mapping, immune deconvolution references, figure-level Source Data, Supplementary Data and R session information together with a tagged code release. Large datasets may be deposited separately with a persistent link. No public archive DOI is assumed here.

## Interpretation and limitations

- MITRA is a transcriptional signature, not a demonstrated signaling pathway or direct measurement of translation, mitochondrial respiration or metabolic flux.
- Human comparisons with unmatched control times are flagged; mouse resistance contrasts compare distinct treatment states and are not necessarily duration-matched. Combination-versus-monotherapy contrasts do not establish synergy.
- Directional partial conjunction testing supports replication across models; correlations and cross-species leading-edge recurrence remain descriptive. Overlapping gene–pathway memberships are not independent observations.
- The primary BY-adjusted ER proteostasis and nucleic-acid sensing gene-level tests yielded no discoveries; descriptive heatmaps and leading-edge annotations do not imply individual gene significance.
- Immune-cell fractions represent relative composition within the modeled immune compartment, not absolute tumor infiltration. Limited murine sample sizes and bulk transcriptomic measurements constrain mechanistic inference.

## Citation

If you use this code or its associated results, please cite the associated manuscript and the original GEO dataset publications. Manuscript citation (provisional):

> Arif S, Nutter GP, Beheshti A. Conserved mitochondrial–cytosolic translational remodeling distinguishes therapeutic response states in HER2-driven cancers. Manuscript.

A journal citation, preprint link and/or archived code DOI should be added when available. The original GEO records are linked above.

## License and attribution

Consult the repository's license, if provided, for code reuse terms. Third-party data, gene-set libraries, annotation resources and deconvolution references remain subject to their respective terms and attribution requirements. A public repository alone does not grant a reuse license; no specific license is asserted in this README.

## Contact

For reproducibility questions, bug reports or suggestions, please use the GitHub Issues tab. Include the relevant script, input snapshot/version, error message and `sessionInfo()` when reporting an issue.
