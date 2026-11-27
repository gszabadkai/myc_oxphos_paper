# Writes scanb_vst.rds, scanb_linear.rds and scanb_pheno.rds: SCAN-B expression, phenotype and symbol map.
source(here::here("R", "helpers", "v00_setup_packages.R"))

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
})

DIR_SCANB <- here::here("data", "external", "scanb")

PATH_VST    <- file.path(DIR_RESULTS, "scanb_vst.rds")
PATH_LINEAR <- file.path(DIR_RESULTS, "scanb_linear.rds")
PATH_PHENO  <- file.path(DIR_RESULTS, "scanb_pheno.rds")

INPUTS <- list(
  counts = c(
    "series/GSE202nnn/GSE202203/suppl/GSE202203_RawCounts_gene_3207.tsv.gz"),
  sm_hiseq = c(
    "series/GSE202nnn/GSE202203/matrix/GSE202203-GPL11154_series_matrix.txt.gz"),
  sm_nextseq = c(
    "series/GSE202nnn/GSE202203/matrix/GSE202203-GPL18573_series_matrix.txt.gz")
)

SCANB_FORBIDDEN <- c(
  "overall survival days", "overall survival years", "overall survival event",
  "relapse free interval days", "relapse free interval years",
  "relapse free interval event",
  "endocrine treated", "chemo treated",
  "esr1 expression", "esr2 expression")

.local_path <- function(key) file.path(DIR_SCANB, basename(INPUTS[[key]][1]))

VROOM_BUF <- 8388608L

.vroom_big <- function(expr) {
  old <- Sys.getenv("VROOM_CONNECTION_SIZE", unset = NA_character_)
  Sys.setenv(VROOM_CONNECTION_SIZE = VROOM_BUF)
  on.exit({
    if (is.na(old)) Sys.unsetenv("VROOM_CONNECTION_SIZE")
    else Sys.setenv(VROOM_CONNECTION_SIZE = old)
  }, add = TRUE)
  force(expr)
}

.sm_header <- function(path) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  out <- character(0)
  repeat {
    l <- readLines(con, n = 1L, warn = FALSE)
    if (!length(l)) break
    out <- c(out, l)
    if (startsWith(l, "!series_matrix_table_begin")) break
  }
  out
}

.sm_field <- function(hdr, tag) {
  l <- hdr[startsWith(hdr, tag)]
  if (!length(l)) return(NULL)
  lapply(l, function(x) {
    v <- strsplit(x, "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", v)
  })
}

.sm_characteristics <- function(hdr, n_samples) {
  ch <- .sm_field(hdr, "!Sample_characteristics_ch1")
  if (is.null(ch)) return(tibble::tibble(.rows = n_samples))

  long <- dplyr::bind_rows(lapply(ch, function(v) {
    kv <- grepl(":", v, fixed = TRUE)
    tibble::tibble(
      sample = seq_along(v),
      key    = ifelse(kv, trimws(sub(":.*$", "", v)), NA_character_),
      value  = ifelse(kv, trimws(sub("^[^:]*:[ ]?", "", v)), NA_character_))
  }))
  long <- long[!is.na(long$key) & nzchar(long$key), , drop = FALSE]
  long$value[long$value %in% c("", "NA", "na", "N/A", "n/a", "null")] <-
    NA_character_

  long <- long %>%
    dplyr::group_by(.data$sample, .data$key) %>%
    dplyr::mutate(key = if (dplyr::n() > 1L)
                          paste0(.data$key, "_", dplyr::row_number())
                        else .data$key) %>%
    dplyr::ungroup()

  wide <- tidyr::pivot_wider(long, names_from = "key", values_from = "value")
  out <- dplyr::left_join(tibble::tibble(sample = seq_len(n_samples)), wide,
                          by = "sample")
  dplyr::select(out, -"sample")
}

.sm_pheno <- function(path) {
  hdr <- .sm_header(path)
  gsm <- .sm_field(hdr, "!Sample_geo_accession")
  ttl <- .sm_field(hdr, "!Sample_title")
  gsm <- gsm[[1]]; ttl <- ttl[[1]]
  ch <- .sm_characteristics(hdr, length(gsm))
  dplyr::bind_cols(tibble::tibble(gsm = gsm, title = ttl), ch)
}

.ID_TRANSFORMS <- list(
  raw            = function(x) x,
  strip_prefix   = function(x) sub("^[A-Za-z][A-Za-z0-9]*_", "", x),
  strip_suffix   = function(x) sub("_[A-Za-z][A-Za-z0-9]*$", "", x),
  scanb_s_token  = function(x) ifelse(grepl("(^|\\.)S[0-9]+(\\.|$)", x),
                                      sub("^.*(^|\\.)(S[0-9]+)(\\.|$).*$", "\\2", x),
                                      NA_character_))

.match_ids <- function(expr_ids, pheno) {
  grid <- expand.grid(col = names(pheno), tf = names(.ID_TRANSFORMS),
                      stringsAsFactors = FALSE)
  grid$score <- vapply(seq_len(nrow(grid)), function(i) {
    v <- .ID_TRANSFORMS[[grid$tf[i]]](trimws(as.character(pheno[[grid$col[i]]])))
    mean(expr_ids %in% v)
  }, numeric(1))
  grid <- grid[order(-grid$score), ]
  list(col = grid$col[1], tf = grid$tf[1])
}

.read_matrix_tsv <- function(path) {
  con <- gzfile(path, "rt")
  hdr <- strsplit(readLines(con, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
  close(con)
  hdr <- gsub('^"|"$', "", hdr)

  con <- gzfile(path, "rt")
  n_field <- length(strsplit(readLines(con, n = 2L, warn = FALSE)[2], "\t",
                             fixed = TRUE)[[1]])
  close(con)

  if (n_field == length(hdr) + 1L) {
    nm <- c("gene", hdr)
  } else if (n_field == length(hdr)) {
    nm <- c("gene", hdr[-1])
  }
  out <- .vroom_big(readr::read_tsv(path, skip = 1L, col_names = nm,
                                    show_col_types = FALSE, progress = FALSE))
  out
}

.numeric_matrix <- function(df, idcol) {
  M <- as.matrix(df[, -1, drop = FALSE])
  rownames(M) <- df[[idcol]]
  M
}

ph_hi <- .sm_pheno(.local_path("sm_hiseq"))
ph_nx <- .sm_pheno(.local_path("sm_nextseq"))
ph_hi$platform <- "GPL11154 (HiSeq 2000)"
ph_nx$platform <- "GPL18573 (NextSeq 500)"

pheno_all <- dplyr::bind_rows(ph_hi, ph_nx)
pheno_all <- dplyr::select(pheno_all, -dplyr::any_of(SCANB_FORBIDDEN))

.num <- function(x) suppressWarnings(as.numeric(x))

pheno <- pheno_all %>%
  dplyr::transmute(
    gsm            = .data$gsm,
    title          = .data$title,
    platform       = .data$platform,
    external_id    = .data$`scanb external id`,
    PAM50          = dplyr::na_if(.data$`pam50 subtype`, "Unclassified"),
    age            = .num(.data$`age at diagnosis`),
    NHG            = .data$nhg,
    tumor_size     = .num(.data$`tumor size`),
    lymph_node     = .data$`lymph node group`,
    er_call        = .data$`er status`,
    pgr_call       = .data$`pgr status`,
    her2_call      = .data$`her2 status`,
    ki67_call      = .data$`ki67 status`,
    clinical_group = .data$`clinical groups`,
    histology      = .data$`histopathological type`)

raw_df <- .read_matrix_tsv(.local_path("counts"))

M <- .numeric_matrix(raw_df, "gene")

counts          <- round(M)
storage.mode(counts) <- "integer"

keep_g <- rowSums(counts >= 10) >= 10
counts <- counts[keep_g, , drop = FALSE]

key <- .match_ids(colnames(counts), pheno)
pheno$sample_id <- .ID_TRANSFORMS[[key$tf]](trimws(as.character(pheno[[key$col]])))

pheno <- pheno[match(colnames(counts), pheno$sample_id), ]

cd  <- data.frame(sample = colnames(counts), row.names = colnames(counts))
dds <- DESeqDataSetFromMatrix(counts, cd, design = ~ 1)
dds <- estimateSizeFactors(dds)

mat_linear <- counts(dds, normalized = TRUE)

vsd     <- vst(dds, blind = TRUE)
mat_vst <- assay(vsd)

gs       <- readRDS(file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
arm_sets <- gs$arm_sets
cov_sets <- gs$covariate_sets
g1       <- readRDS(file.path(DIR_RESULTS, "g1_overlap_audit.rds"))
felsher_ma <- g1$estimators_stripped$FELSHER

sets <- c(arm_sets["OXPHOS subunits"],
          cov_sets[c("PROLIF_DISJOINT", "PROLIF_STD")],
          list(`Felsher M-a (stripped 61)` = felsher_ma))

mitocarta_background <- suppressWarnings(readxl::read_xls(PATH_MITOCARTA, sheet = 3))

MATRIX_SYMBOLS <- rownames(mat_vst)
MC_SYMBOLS     <- unique(mitocarta_background$Symbol)

.syn_map <- local({
  syn <- strsplit(ifelse(is.na(mitocarta_background$Synonyms), "",
                         mitocarta_background$Synonyms), "|", fixed = TRUE)
  tibble::tibble(symbol = rep(mitocarta_background$Symbol, lengths(syn)),
                 alias  = unlist(syn)) %>%
    dplyr::filter(!is.na(alias), alias != "", alias != symbol) %>%
    dplyr::distinct()
})

.build_symbol_map <- function(genes) {
  genes   <- sort(unique(genes[!is.na(genes) & genes != ""]))
  present <- genes %in% MATRIX_SYMBOLS
  out     <- stats::setNames(genes, genes)

  for (i in which(!present)) {
    g    <- genes[[i]]
    cand <- .syn_map$alias[.syn_map$symbol == g]
    cand <- cand[cand %in% MATRIX_SYMBOLS]
    cand <- cand[!(cand %in% MC_SYMBOLS & cand != g)]
    cand <- setdiff(cand, genes)
    if (length(cand) == 1L) {
      out[[g]]    <- cand
    }
  }
  list(map = out)
}

bm           <- .build_symbol_map(unlist(sets, use.names = FALSE))
symbol_map   <- bm$map

saveRDS(list(mat = mat_linear),
        PATH_LINEAR)
saveRDS(list(mat = mat_vst),
        PATH_VST)
saveRDS(list(pheno = pheno,
             symbol_map = symbol_map), PATH_PHENO)
