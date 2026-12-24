###############################################################################
# Merge All fgsea Results
# Exon20-Cancer-Project
# Author: Shehbeel Arif
###############################################################################

## LOAD LIBRARIES
library(tidyverse)

###############################################################################
## SET DIRECTORIES
###############################################################################

root_dir <- path.expand("~/Documents/Exon20-Cancer-Project")

analysis_dir <- file.path(root_dir, "analyses", "fgsea")
results_dir  <- file.path(analysis_dir, "results")

output_file <- file.path(
  results_dir,
  "ALL_fgsea_merged_results.csv"
)

###############################################################################
## IDENTIFY FGSEA RESULT FILES
###############################################################################

fgsea_files <- list.files(
  path = results_dir,
  pattern = "_fgsea_ALL\\.csv$",
  full.names = TRUE
)

# Exclude previously consolidated result files
fgsea_files <- fgsea_files[
  !grepl("^ALL_COMPARISONS", basename(fgsea_files)) &
    !grepl("^ALL_fgsea", basename(fgsea_files))
]

# Check that files exist
if (length(fgsea_files) == 0) {
  stop("No individual fgsea result files found in: ", results_dir)
}

message("Number of fgsea files found: ", length(fgsea_files))

print(basename(fgsea_files))

###############################################################################
## IMPORT AND MERGE ALL RESULTS
###############################################################################

all_fgsea_results <- purrr::map_dfr(
  fgsea_files,
  function(file) {
    
    df <- readr::read_csv(
      file,
      show_col_types = FALSE
    )
    
    df$Source_file <- basename(file)
    
    return(df)
  }
)

message(
  "Total rows before duplicate removal: ",
  nrow(all_fgsea_results)
)

###############################################################################
## VALIDATE REQUIRED COLUMNS
###############################################################################

required_columns <- c(
  "Comparison",
  "pathway",
  "NES",
  "pval",
  "padj"
)

missing_columns <- setdiff(
  required_columns,
  colnames(all_fgsea_results)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

###############################################################################
## REMOVE DUPLICATE RESULTS
###############################################################################

# Identify duplicated comparison-pathway combinations
duplicate_results <- all_fgsea_results %>%
  dplyr::count(Comparison, pathway, name = "n") %>%
  dplyr::filter(n > 1)

if (nrow(duplicate_results) > 0) {
  
  warning(
    "Duplicate comparison-pathway combinations detected. ",
    "Inspect duplicate_results before interpreting results."
  )
  
  print(duplicate_results)
}

# Remove identical analytical results, ignoring source filename
all_fgsea_results <- all_fgsea_results %>%
  dplyr::distinct(
    dplyr::across(-Source_file),
    .keep_all = TRUE
  )

###############################################################################
## CALCULATE GLOBAL FDR
###############################################################################

# Benjamini-Hochberg correction across all pathway tests
# Original module-specific and GMT-specific FDR values are preserved

all_fgsea_results <- all_fgsea_results %>%
  dplyr::mutate(
    padj_global = p.adjust(pval, method = "BH")
  )

###############################################################################
## ORGANIZE RESULTS
###############################################################################

all_fgsea_results <- all_fgsea_results %>%
  dplyr::relocate(
    dplyr::any_of(c(
      "Dataset",
      "Species",
      "Model",
      "Comparison",
      "Numerator",
      "Denominator",
      "Contrast_type",
      "Module",
      "pathway",
      "size",
      "ES",
      "NES",
      "pval",
      "padj",
      "padj_module",
      "padj_all_GMT",
      "padj_global",
      "leadingEdge",
      "Source_file"
    ))
  ) %>%
  dplyr::arrange(
    dplyr::across(
      dplyr::any_of(c(
        "Species",
        "Dataset",
        "Model",
        "Comparison",
        "Module"
      ))
    ),
    padj,
    dplyr::desc(NES)
  )

###############################################################################
## EXPORT MERGED FGSEA RESULTS
###############################################################################

readr::write_csv(
  all_fgsea_results,
  output_file
)

###############################################################################
## SUMMARY
###############################################################################

cat("\n")
cat("====================================================\n")
cat("        FGSEA RESULTS MERGED SUCCESSFULLY\n")
cat("====================================================\n")
cat("Files merged:       ", length(fgsea_files), "\n")
cat("Total result rows:  ", nrow(all_fgsea_results), "\n")
cat("Unique comparisons: ", n_distinct(all_fgsea_results$Comparison), "\n")
cat("Unique pathways:    ", n_distinct(all_fgsea_results$pathway), "\n")
cat("FDR < 0.25:         ", sum(all_fgsea_results$padj < 0.25, na.rm = TRUE), "\n")
cat("FDR < 0.05:         ", sum(all_fgsea_results$padj < 0.05, na.rm = TRUE), "\n")
cat("Global FDR < 0.05:  ", sum(all_fgsea_results$padj_global < 0.05, na.rm = TRUE), "\n")
cat("----------------------------------------------------\n")
cat("Output file:\n", output_file, "\n")
cat("====================================================\n")

###############################################################################
## SUMMARY BY DATASET AND BIOLOGICAL MODULE
###############################################################################

if (all(c("Dataset", "Species", "Module") %in%
        colnames(all_fgsea_results))) {
  
  summary_df <- all_fgsea_results %>%
    dplyr::group_by(Dataset, Species, Module) %>%
    dplyr::summarise(
      Comparisons = n_distinct(Comparison),
      Pathways = n_distinct(pathway),
      Total_tests = n(),
      Significant_FDR_025 = sum(padj < 0.25, na.rm = TRUE),
      Significant_FDR_005 = sum(padj < 0.05, na.rm = TRUE),
      Significant_Global_FDR_005 = sum(
        padj_global < 0.05,
        na.rm = TRUE
      ),
      Positive_NES_FDR_025 = sum(
        NES > 0 & padj < 0.25,
        na.rm = TRUE
      ),
      Negative_NES_FDR_025 = sum(
        NES < 0 & padj < 0.25,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  print(summary_df, n = Inf)
}

###############################################################################
## END OF SCRIPT
###############################################################################