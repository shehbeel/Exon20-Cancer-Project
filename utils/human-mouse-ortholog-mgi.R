# Build the original MGI one-human/one-mouse symbol mapping.
# Run explicitly from the repository root, or set EXON20_ROOT.
# A pinned local report is preferable to a live database for reproducibility.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})
root_dir <- normalizePath(Sys.getenv("EXON20_ROOT", unset = getwd()), mustWork = TRUE)
output_file <- file.path(root_dir, "data", "genesets", "human_mouse_one_to_one_orthologs_MGI.csv")

mgi_url <- paste0(
  "https://www.informatics.jax.org/",
  "downloads/reports/HOM_MouseHumanSequence.rpt"
)

# Optional local snapshot: keep the original report used for the manuscript.
mgi_input <- Sys.getenv("EXON20_MGI_REPORT", unset = mgi_url)
mgi <- readr::read_tsv(
  mgi_input,
  show_col_types = FALSE,
  col_types = cols(.default = col_character())
)

# Inspect the original database column names
print(names(mgi))

mgi_long <- mgi %>%
  transmute(
    Class = `DB Class Key`,
    Taxon = `NCBI Taxon ID`,
    Symbol = trimws(Symbol),
    Gene_ID = `EntrezGene ID`
  ) %>%
  filter(
    Taxon %in% c("9606", "10090"),
    !is.na(Symbol),
    nzchar(Symbol),
    !is.na(Gene_ID),
    nzchar(Gene_ID)
  ) %>%
  distinct()

# Determine human and mouse gene counts per class

class_counts <- mgi_long %>%
  group_by(Class) %>%
  summarise(
    Human_N = n_distinct(Gene_ID[Taxon == "9606"]),
    Mouse_N = n_distinct(Gene_ID[Taxon == "10090"]),
    .groups = "drop"
  ) %>%
  filter(
    Human_N == 1,
    Mouse_N == 1
  )

# Extract one-human/one-mouse classes

mgi_1to1 <- mgi_long %>%
  semi_join(class_counts, by = "Class") %>%
  mutate(
    Species = if_else(
      Taxon == "9606",
      "Human",
      "Mouse"
    )
  ) %>%
  dplyr::select(Class, Species, Symbol) %>%
  distinct()

# Ensure one symbol per class and species

mgi_1to1 <- mgi_1to1 %>%
  group_by(Class, Species) %>%
  filter(n() == 1L) %>%
  ungroup() %>%
  pivot_wider(
    names_from = Species,
    values_from = Symbol
  ) %>%
  filter(
    !is.na(Human),
    !is.na(Mouse)
  ) %>%
  distinct(Human, Mouse) %>%
  add_count(toupper(Human), name = "Human_N") %>%
  add_count(toupper(Mouse), name = "Mouse_N") %>%
  filter(
    Human_N == 1,
    Mouse_N == 1
  ) %>%
  dplyr::select(Human, Mouse) %>%
  arrange(Human)

dir.create(
  dirname(output_file),
  recursive = TRUE,
  showWarnings = FALSE
)

write_csv(
  mgi_1to1,
  output_file
)

message(
  "MGI one-human/one-mouse pairs: ",
  nrow(mgi_1to1)
)

# Record the source and the exact mapping checksum without modifying the mapping.
write_csv(tibble::tibble(
  Source = mgi_input,
  Generated_UTC = format(Sys.time(), tz = "UTC", usetz = TRUE),
  Mapping_MD5 = unname(tools::md5sum(output_file)),
  Pairs = nrow(mgi_1to1)
), sub("[.]csv$", "_provenance.csv", output_file))
