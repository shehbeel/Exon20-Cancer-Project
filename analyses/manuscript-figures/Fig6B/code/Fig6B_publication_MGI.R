# Run independently from the repository root (or set EXON20_ROOT).
# A private environment prevents panel-specific variables from masking shared helpers.
local({
  panel_id <- "Fig6B"
  project_root <- Sys.getenv("EXON20_ROOT", unset = "")
  if (!nzchar(project_root)) {
    script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    candidates <- c(getwd(), if (length(script_arg)) dirname(sub("^--file=", "", script_arg[1L])))
    for (candidate in candidates) {
      candidate <- normalizePath(candidate, mustWork = FALSE)
      repeat {
        if (file.exists(file.path(candidate, "utils", "00-figure-helpers.R"))) {
          project_root <- candidate
          break
        }
        parent <- dirname(candidate)
        if (identical(parent, candidate)) break
        candidate <- parent
      }
      if (nzchar(project_root)) break
    }
  }
  if (!nzchar(project_root)) stop("Set EXON20_ROOT to the Exon20-Cancer-Project directory.")
  source(file.path(project_root, "utils", "00-figure-helpers.R"), local = TRUE)

  # ============================================================
  # Figure 6B | Recurrent same-pathway MGI ortholog candidates
  # ============================================================

  # ============================================================
  # MGI orthology input
  # ============================================================
  # Supported inputs:
  #   1. An existing MGI-derived CSV with Human and Mouse columns
  #      (recommended if you already generated a working mapping).
  #   2. MGI HOM_MouseHumanSequence.rpt (or HOM_AllOrganism.rpt).
  #   3. MGI HOM_ProteinCoding.rpt (direct 1:1 protein-coding report).
  # Raw reports are filtered to a single human gene and a single mouse
  # gene per homology class. Ambiguous symbol-to-symbol pairs are excluded.
  # No use of Ensembl, biomaRt, HomoloGene or cross-species case matching.

  mgi_url <- "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"

  find_mgi_file <- function(MGI_FILE, DOWNLOAD_MGI) {
    if (!is.null(MGI_FILE)) {
      if (length(MGI_FILE) != 1L || !file.exists(MGI_FILE))
        stop("MGI_FILE does not exist: ", MGI_FILE)
      return(normalizePath(MGI_FILE, mustWork = TRUE))
    }
    dirs <- unique(c(file.path(root_dir, "data", "genesets"),
                     file.path(root_dir, "genesets"), root_dir))
    hits <- unlist(lapply(dirs[dir.exists(dirs)], function(dir) {
      list.files(dir, pattern = "^(human_mouse_one_to_one_orthologs_mgi\\.csv|human_mouse_mgi_orthologs\\.csv|HOM_MouseHumanSequence\\.rpt|HOM_AllOrganism\\.rpt|HOM_ProteinCoding\\.rpt)$",
                 ignore.case = TRUE, full.names = TRUE)
    }), use.names = FALSE)
    hits <- unique(normalizePath(hits, mustWork = FALSE))
    if (length(hits)) {
      csv <- hits[grepl("\\.csv$", hits, ignore.case = TRUE)]
      chosen <- if (length(csv)) csv[[1L]] else hits[[1L]]
      if (length(hits) > 1L)
        message("Multiple MGI inputs found; selected ", chosen,
                ". Set MGI_FILE explicitly to use another.")
      return(chosen)
    }
    if (!DOWNLOAD_MGI)
      stop("No MGI report or MGI ortholog CSV found. Set MGI_FILE to your working MGI file.")
    dest <- file.path(root_dir, "data", "genesets", "HOM_MouseHumanSequence.rpt")
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile("mgi_", tmpdir = dirname(dest), fileext = ".rpt")
    on.exit(unlink(tmp), add = TRUE)
    message("Downloading MGI human–mouse homology report...")
    status <- tryCatch(utils::download.file(mgi_url, tmp, mode = "wb", quiet = TRUE),
                       error = function(e) stop("MGI download failed. Supply your local MGI file. ",
                                                conditionMessage(e)))
    if (!identical(as.integer(status), 0L) || !file.exists(tmp) ||
        is.na(file.info(tmp)$size) || file.info(tmp)$size == 0)
      stop("MGI download did not complete; use your local report.")
    # Guard against inadvertently saving a website/error page.
    first <- readLines(tmp, n = 1L, warn = FALSE)
    if (!length(first) || length(strsplit(first, "\t", fixed = TRUE)[[1]]) < 5L)
      stop("Downloaded content is not a tab-delimited MGI report.")
    if (!file.rename(tmp, dest)) stop("Could not cache the MGI report: ", dest)
    normalizePath(dest, mustWork = TRUE)
  }

  mgi_name_key <- function(s) gsub("[^a-z0-9]", "", tolower(s))

  mgi_column <- function(dat, aliases) {
    index <- which(mgi_name_key(names(dat)) %in% mgi_name_key(aliases))
    if (length(index) != 1L)
      stop("Expected one column matching: ", paste(aliases, collapse = ", "),
           ". Available columns: ", paste(names(dat), collapse = "; "))
    dat[[index]]
  }

  read_mgi_pairs <- function(file) {
    is_csv <- grepl("\\.csv$", file, ignore.case = TRUE)
    if (is_csv) {
      # The CSV must be derived from MGI; names alone cannot prove provenance.
      raw <- readr::read_csv(file, show_col_types = FALSE,
        col_types = readr::cols(.default = readr::col_character()))
      input <- tibble::tibble(
        Human = mgi_column(raw, c("Human", "Human symbol", "Human gene symbol", "Human gene", "Homo sapiens")),
        Mouse = mgi_column(raw, c("Mouse", "Mouse symbol", "Mouse gene symbol", "Mouse gene", "Mus musculus"))
      )
      method <- "User-supplied MGI-derived symbol pairs; retain unambiguous 1:1 pairs"
      class_audit <- NULL
    } else if (grepl("^HOM_ProteinCoding[.]rpt$", basename(file), ignore.case = TRUE)) {
      raw <- readr::read_tsv(file, show_col_types = FALSE, trim_ws = TRUE,
        col_types = readr::cols(.default = readr::col_character()))
      input <- tibble::tibble(
        Human = mgi_column(raw, c("Human Gene Symbol", "Human Symbol")),
        Mouse = mgi_column(raw, c("Mouse Gene Symbol", "Mouse Symbol"))
      )
      method <- "MGI direct protein-coding one-to-one orthology report"
      class_audit <- NULL
    } else {
      raw <- readr::read_tsv(file, show_col_types = FALSE, trim_ws = TRUE,
        col_types = readr::cols(.default = readr::col_character()))
      # MGI's documented report columns. Taxonomy IDs avoid species-name ambiguity.
      rec <- tibble::tibble(
        Class = trimws(mgi_column(raw, c("DB Class Key", "Homology Class Key", "Homology Class ID"))),
        Taxon = trimws(mgi_column(raw, c("NCBI Taxon ID", "Taxon ID", "Taxonomy ID"))),
        Symbol = trimws(mgi_column(raw, c("Symbol", "Gene symbol"))),
        Entrez = trimws(mgi_column(raw, c("EntrezGene ID", "Entrez Gene ID", "NCBI Gene ID")))
      ) %>%
        dplyr::filter(Taxon %in% c("9606", "10090"), !is.na(Class), nzchar(Class)) %>%
        dplyr::distinct()
      if (!nrow(rec)) stop("No human or mouse records recognized in the MGI report.")
      # Evaluate the entire human/mouse class BEFORE discarding any missing symbols.
      # A class with multiple genes in either species is not considered 1:1.
      class_audit <- rec %>%
        dplyr::group_by(Class) %>%
        dplyr::summarise(
          N_human = sum(Taxon == "9606"),
          N_mouse = sum(Taxon == "10090"),
          Missing_symbol = any(is.na(Symbol) | !nzchar(Symbol)),
          .groups = "drop"
        ) %>%
        dplyr::mutate(One_to_one_class = N_human == 1L & N_mouse == 1L & !Missing_symbol)
      valid <- class_audit %>% dplyr::filter(One_to_one_class)
      # Exclude symbols attached to multiple human/mouse homology classes,
      # even if one of those classes happens to contain a single pair.
      multi <- rec %>%
        dplyr::filter(!is.na(Symbol), nzchar(Symbol)) %>%
        dplyr::mutate(Symbol_key = toupper(Symbol)) %>%
        dplyr::distinct(Taxon, Symbol_key, Class) %>%
        dplyr::count(Taxon, Symbol_key, name = "N_classes") %>%
        dplyr::filter(N_classes > 1L)
      elig <- rec %>%
        dplyr::semi_join(valid, by = "Class") %>%
        dplyr::mutate(Symbol_key = toupper(Symbol)) %>%
        dplyr::anti_join(multi, by = c("Taxon", "Symbol_key"))
      hh <- elig %>% dplyr::filter(Taxon == "9606") %>%
        dplyr::transmute(Class, Human = Symbol, Human_Entrez = Entrez)
      mm <- elig %>% dplyr::filter(Taxon == "10090") %>%
        dplyr::transmute(Class, Mouse = Symbol, Mouse_Entrez = Entrez)
      input <- dplyr::inner_join(hh, mm, by = "Class")
      method <- "MGI/Alliance homology classes: 1 human and 1 mouse record; ambiguous symbols excluded"
    }

    # The uppercase keys are ONLY used for matching an experimental gene
    # to its own species' official symbol, never to infer orthologs.
    input <- input %>%
      dplyr::mutate(Human = trimws(Human), Mouse = trimws(Mouse),
                   H_key = toupper(Human), M_key = toupper(Mouse)) %>%
      dplyr::filter(!is.na(H_key), !is.na(M_key), nzchar(H_key), nzchar(M_key))
    bad <- input %>%
      dplyr::distinct(H_key, M_key)
    bad_h <- bad %>% dplyr::count(H_key) %>% dplyr::filter(n > 1L)
    bad_m <- bad %>% dplyr::count(M_key) %>% dplyr::filter(n > 1L)
    excluded <- input %>%
      dplyr::filter(H_key %in% bad_h$H_key | M_key %in% bad_m$M_key)
    pairs <- input %>%
      dplyr::filter(!H_key %in% bad_h$H_key, !M_key %in% bad_m$M_key) %>%
      dplyr::arrange(H_key, M_key, Human, Mouse) %>%
      dplyr::distinct(H_key, M_key, .keep_all = TRUE)
    if (!nrow(pairs) || anyDuplicated(pairs$H_key) || anyDuplicated(pairs$M_key))
      stop("No valid unambiguous one-to-one MGI pairs remain.")
    list(pairs = pairs, excluded = excluded, class_audit = class_audit,
         method = method)
  }

  # ============================================================
  # Figure 6B analysis and plot
  # ============================================================
  run_fig6B <- function(MGI_FILE = NULL, MGI_SOURCE = NA_character_,
    DOWNLOAD_MGI = TRUE, MIN_MODELS = 3L, EMPTY_FALLBACK = c("all", "none"),
    W = 8.5, H = NULL, ROW_HEIGHT = .23, SHOW_CAPTION = TRUE,
    ID = "Fig6B_MGI_conserved_candidates") {
    EMPTY_FALLBACK <- match.arg(EMPTY_FALLBACK)
    x <- f6_inputs(); rows <- dplyr::filter(f6_rows(), Biology == "MITRA")
    stopifnot(length(MIN_MODELS) == 1L, is.finite(MIN_MODELS),
              MIN_MODELS == as.integer(MIN_MODELS), MIN_MODELS >= 1,
              MIN_MODELS <= x$nmodels)
    file <- find_mgi_file(MGI_FILE, DOWNLOAD_MGI)
    mgi <- read_mgi_pairs(file)
    ortho <- mgi$pairs
    message("MGI orthology: ", nrow(ortho), " unambiguous one-to-one pairs.")
    readr::write_csv(ortho, file.path(out, paste0(ID, "_orthology_pairs.csv")))
    readr::write_csv(mgi$excluded, file.path(out, paste0(ID, "_ambiguous_symbol_pairs.csv")))
    if (!is.null(mgi$class_audit))
      readr::write_csv(mgi$class_audit, file.path(out, paste0(ID, "_homology_class_audit.csv")))
    readr::write_csv(tibble::tibble(
      Database = "MGI / Alliance of Genome Resources",
      File = file, MD5 = unname(tools::md5sum(file)),
      Report_URL = if (grepl("\\.csv$", file, ignore.case = TRUE)) NA_character_ else if (grepl("HOM_AllOrganism", basename(file), ignore.case = TRUE)) sub("HOM_MouseHumanSequence", "HOM_AllOrganism", mgi_url, fixed = TRUE) else if (grepl("HOM_ProteinCoding", basename(file), ignore.case = TRUE)) sub("HOM_MouseHumanSequence", "HOM_ProteinCoding", mgi_url, fixed = TRUE) else mgi_url,
      Resource_release_or_download_date = MGI_SOURCE,
      Input_file_modified = as.character(file.info(file)$mtime),
      Analysis_date = as.character(Sys.Date()),
      Mapping_method = mgi$method, Pairs = nrow(ortho),
      Pathway_FDR = FDR, Q_column = FDR_COLUMN, Min_models = MIN_MODELS),
      file.path(out, paste0(ID, "_orthology_provenance.csv")))
    if (is.na(MGI_SOURCE) || !nzchar(MGI_SOURCE))
      message("For the manuscript, record the actual MGI report release or retrieval date in MGI_SOURCE.")
    get_edges <- function(cm) {
      xx <- d %>% dplyr::filter(Comparison %in% cm$Comparison, Key %in% rows$Key,
         is.finite(Q), Q >= 0, Q < FDR, NES < 0)
      lead(xx)
    }
    he <- get_edges(x$h) %>% dplyr::mutate(H_key = toupper(trimws(Gene))) %>%
      dplyr::left_join(dplyr::select(x$h, Comparison, Model_id, Drug, Time, Unmatched), by = "Comparison")
    me <- get_edges(x$m) %>% dplyr::mutate(M_key = toupper(trimws(Gene)))
    # The pathway inventory includes nonsignificant and missing comparisons.
    readr::write_csv(f6_grid(x$h, rows), file.path(out, paste0(ID, "_human_pathway_audit.csv")))
    readr::write_csv(f6_grid(x$m, rows), file.path(out, paste0(ID, "_mouse_pathway_audit.csv")))
    ha <- dplyr::left_join(he, ortho, by = "H_key")
    ma <- dplyr::left_join(me, ortho, by = "M_key")
    readr::write_csv(ha, file.path(out, paste0(ID, "_human_edge_mapping.csv")))
    readr::write_csv(ma, file.path(out, paste0(ID, "_mouse_edge_mapping.csv")))
    coverage <- dplyr::bind_rows(
      tibble::tibble(Species = "Human", Memberships = nrow(ha), Mapped = sum(!is.na(ha$Mouse)),
        Unique_genes = dplyr::n_distinct(ha$H_key), Unique_mapped = dplyr::n_distinct(ha$H_key[!is.na(ha$Mouse)])),
      tibble::tibble(Species = "Mouse", Memberships = nrow(ma), Mapped = sum(!is.na(ma$Human)),
        Unique_genes = dplyr::n_distinct(ma$M_key), Unique_mapped = dplyr::n_distinct(ma$M_key[!is.na(ma$Human)]))) %>%
      dplyr::mutate(Membership_fraction = ifelse(Memberships > 0, Mapped/Memberships, NA_real_),
        Unique_fraction = ifelse(Unique_genes > 0, Unique_mapped/Unique_genes, NA_real_))
    readr::write_csv(coverage, file.path(out, paste0(ID, "_orthology_coverage.csv")))
    print(coverage)
    # Same ortholog pair AND same curated pathway in both species.
    shared <- ha %>% dplyr::filter(!is.na(Mouse)) %>%
      dplyr::semi_join(dplyr::filter(ma, !is.na(Human)), by = c("H_key", "M_key", "Key")) %>%
      dplyr::distinct(Human, Mouse, H_key, M_key, Key, Model_id, Comparison, .keep_all = TRUE)
    readr::write_csv(shared, file.path(out, paste0(ID, "_shared_memberships.csv")))
    pairs <- shared %>% dplyr::group_by(Human, Mouse, Key) %>%
      dplyr::summarise(Models = dplyr::n_distinct(Model_id), Comparisons = dplyr::n_distinct(Comparison),
        Model_list = paste(sort(unique(Model_id)), collapse = "; "), .groups = "drop") %>%
      dplyr::left_join(rows, by = "Key") %>% dplyr::mutate(Recurrent = Models >= MIN_MODELS)
    candidates <- shared %>% dplyr::group_by(Human, Mouse) %>%
      dplyr::summarise(Models_any_path = dplyr::n_distinct(Model_id), Comparisons = dplyr::n_distinct(Comparison),
        Pathways = dplyr::n_distinct(Key), .groups = "drop") %>%
      dplyr::left_join(pairs %>% dplyr::group_by(Human, Mouse) %>%
        dplyr::summarise(Max_same_path_models = max(Models), Recurrent = any(Recurrent), .groups = "drop"), by = c("Human", "Mouse")) %>%
      dplyr::arrange(dplyr::desc(Max_same_path_models), dplyr::desc(Models_any_path), Human)
    readr::write_csv(pairs, file.path(out, paste0(ID, "_all_gene_pathway_pairs.csv")))
    readr::write_csv(candidates, file.path(out, paste0(ID, "_all_candidates.csv")))
    if (!nrow(pairs)) { message("No shared negative leading edges; audits saved."); return(invisible(list(plot = NULL, candidates = candidates, coverage = coverage))) }
    keep <- dplyr::filter(candidates, Recurrent)
    fallback <- !nrow(keep)
    if (fallback && EMPTY_FALLBACK == "none") { message("No recurrent pairs at requested threshold; audits saved."); return(invisible(list(plot = NULL, candidates = candidates, coverage = coverage))) }
    if (fallback) keep <- candidates
    # ============================================================
    # Figure 6B | Horizontal conserved ortholog dot plot
    # ============================================================

    z <- pairs %>%
      dplyr::semi_join(keep, by = c("Human", "Mouse")) %>%
      dplyr::mutate(

        # Highest-recurrence genes on the left
        Human = factor(
          Human,
          levels = as.character(keep$Human)
        ),

        # Biological pathways from top to bottom
        Display = factor(
          Display,
          levels = rev(rows$Display)
        ),

        Support = ifelse(
          Recurrent,
          "Meets recurrence threshold",
          "Below recurrence threshold"
        )
      )

    # ============================================================
    # Figure dimensions
    # ============================================================

    if (is.null(W)) {
      W <- max(10, 2.5 + 0.17 * nrow(keep))
    }

    if (is.null(H)) {
      H <- 3.8
    }

    # Adjustable appearance
    GENE_FONT_SIZE    <- 12
    PATHWAY_FONT_SIZE <- 18
    POINT_MAX         <- 9
    POINT_STROKE      <- 0.8
    GENE_ANGLE        <- 45

    # ============================================================
    # Figure caption
    # ============================================================

    cap <- paste0(

      if (fallback) {
        "Descriptive fallback: no gene-pathway pair meets the recurrence threshold. "
      } else {
        "Genes included if any same-pathway pair meets the recurrence threshold. "
      },

      "Dots indicate shared leading-edge membership in negatively enriched pathways ",
      "(pathway q < ", FDR, ") in mouse TAK vs vehicle and human treatment contrasts. ",
      "Circle size indicates the number of distinct human models. ",
      "Filled circles indicate recurrence across at least ", MIN_MODELS,
      " human models within the same pathway. ",
      "MGI one-to-one orthology. Blank = no qualifying shared membership."
    )

    # ============================================================
    # Horizontal dot plot
    # ============================================================

    p <- ggplot2::ggplot(
      z,
      ggplot2::aes(
        x = Human,
        y = Display
      )
    ) +

      # Conserved ortholog memberships
      ggplot2::geom_point(
        ggplot2::aes(
          size = Models,
          fill = Support
        ),
        shape = 21,
        colour = teal,
        stroke = POINT_STROKE
      ) +

      # Filled versus open circles
      ggplot2::scale_fill_manual(
        values = c(
          "Meets recurrence threshold" = teal,
          "Below recurrence threshold" = "white"
        ),
        name = NULL
      ) +

      # Circle area reflects number of human models
      ggplot2::scale_size_area(
        max_size = POINT_MAX,
        limits = c(0, x$nmodels),
        breaks = seq_len(x$nmodels),
        name = "Human models"
      ) +

      # Gene symbols
      ggplot2::scale_x_discrete(
        drop = FALSE,
        expand = ggplot2::expansion(add = 0.6)
      ) +

      # Pathway names
      ggplot2::scale_y_discrete(
        drop = FALSE,
        labels = c(
          "OXPHOS" = "OXPHOS",
          "MT-ribosome" = "MT-ribosome",
          "Cyto-ribosome biog." = "Cyto-ribosome biog.",
          "Protein import" = "Protein import"
        ),
        expand = ggplot2::expansion(add = 0.55)
      ) +

      # Compact horizontal legends
      ggplot2::guides(

        size = ggplot2::guide_legend(
          order = 1,
          nrow = 1,
          title.position = "left",
          override.aes = list(fill = teal)
        ),

        fill = ggplot2::guide_legend(
          order = 2,
          nrow = 1,
          override.aes = list(size = 3.5)
        )
      ) +

      f6_theme(axis_text = 11, axis_title = 11, legend = 14, strip = 14) +

      ggplot2::theme(

        # Gene symbols
        axis.text.x = ggplot2::element_text(
          size = GENE_FONT_SIZE,
          face = "italic",
          angle = GENE_ANGLE,
          hjust = 1,
          vjust = 1,
          colour = "#20252A",
          margin = ggplot2::margin(t = 4)
        ),

        # Pathway names
        axis.text.y = ggplot2::element_text(
          size = PATHWAY_FONT_SIZE,
          face = "plain",
          colour = "#20252A"
        ),

        # Subtle vertical guides
        panel.grid.major.x = ggplot2::element_line(
          colour = "#F1F3F5",
          linewidth = 0.25
        ),

        panel.grid.major.y = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),

        axis.line = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),

        # Legend spacing
        legend.position = "bottom",
        legend.box = "vertical",
        legend.spacing.y = grid::unit(0.05, "cm"),
        legend.box.spacing = grid::unit(0.05, "cm"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),

        # Figure margins
        plot.margin = ggplot2::margin(8, 10, 5, 8)

      ) +

      ggplot2::labs(
        x = NULL,
        y = NULL,
        title = NULL,
        caption = if (SHOW_CAPTION) {
          stringr::str_wrap(cap, width = floor(W * 13))
        } else {
          NULL
        }
      )

    # ============================================================
    # Export
    # ============================================================

    plot_id <- paste0(
      ID,
      "_horizontal",
      if (fallback) "_descriptive_all" else "_recurrent"
    )

    f6_save(
      p,
      plot_id,
      z,
      W,
      H
    )

    preview_plot(p)

    invisible(list(
      plot = p,
      candidates = candidates,
      pairs = pairs,
      shared = shared,
      coverage = coverage,
      displayed = z
    ))
  }

  # ============================================================
  # RUN: edit these settings as needed
  # ============================================================
  # For the MGI CSV you already created, use the exact filename, e.g.:
  # MGI_FILE <- file.path(root_dir, "data", "genesets",
  #                      "human_mouse_one_to_one_orthologs_mgi.csv")
  # Alternatively specify the local HOM_MouseHumanSequence.rpt report.
  # NULL automatically searches both genesets folders, then downloads MGI
  # only if no local file is found.
  #MGI_FILE <- NULL
  MGI_FILE <- file.path(
    root_dir,
    "data",
    "genesets",
    "human_mouse_one_to_one_orthologs_mgi.csv"
  )
  # Keep the original preferred file; accept the case used by the mapping generator.
  if (!file.exists(MGI_FILE)) {
    generated_file <- file.path(root_dir, "data", "genesets",
                                "human_mouse_one_to_one_orthologs_MGI.csv")
    if (file.exists(generated_file)) MGI_FILE <- generated_file
  }
  MGI_SOURCE <- NA_character_  # e.g. "MGI report retrieved YYYY-MM-DD"

  fig6B <- run_fig6B(
    MGI_FILE = MGI_FILE,
    MGI_SOURCE = MGI_SOURCE,
    DOWNLOAD_MGI = FALSE,
    MIN_MODELS = 3L,
    EMPTY_FALLBACK = "all",
    W = 18,
    H = 3.8,
    SHOW_CAPTION = TRUE
  )

  # Record actual package versions for reproducibility.
  writeLines(capture.output(utils::sessionInfo()), file.path(results_dir, "session_info.txt"))
})
