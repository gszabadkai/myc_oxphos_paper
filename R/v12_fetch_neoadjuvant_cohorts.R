# Writes neoadjuvant_cohorts.rds: expression and phenotype of GSE194040, GSE164458 and GSE25066.
source(here::here("R", "helpers", "v00_setup_packages.R"))

DIR_NEO <- here::here("data", "external", "neoadjuvant")

INPUTS <- list(
  ispy2_expr = c(
    "series/GSE194nnn/GSE194040/suppl/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz"),
  ispy2_sm_a = c(
    "series/GSE194nnn/GSE194040/matrix/GSE194040-GPL20078_series_matrix.txt.gz"),
  ispy2_sm_b = c(
    "series/GSE194nnn/GSE194040/matrix/GSE194040-GPL30493_series_matrix.txt.gz"),
  brightness_expr = c(
    "series/GSE164nnn/GSE164458/suppl/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz"),
  brightness_sm = c(
    "series/GSE164nnn/GSE164458/matrix/GSE164458_series_matrix.txt.gz"),
  hatzis_sm = c(
    "series/GSE25nnn/GSE25066/matrix/GSE25066_series_matrix.txt.gz"),
  gpl96_annot = c(
    "platforms/GPLnnn/GPL96/annot/GPL96.annot.gz")
)

.local_path <- function(key) file.path(DIR_NEO, basename(INPUTS[[key]][1]))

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

.sm_table <- function(path) {
  hdr <- .sm_header(path)
  .vroom_big(readr::read_tsv(path, skip = length(hdr), comment = "!",
                             show_col_types = FALSE, progress = FALSE))
}

.ID_TRANSFORMS <- list(
  raw          = function(x) x,
  strip_prefix = function(x) sub("^[A-Za-z][A-Za-z0-9]*_", "", x),
  strip_suffix = function(x) sub("_[A-Za-z][A-Za-z0-9]*$", "", x))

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

.align_pheno <- function(pheno, expr_ids, m) {
  pheno$sample_id <- .ID_TRANSFORMS[[m$tf]](trimws(as.character(pheno[[m$col]])))
  out <- pheno[match(expr_ids, pheno$sample_id), ]
  out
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

ispy2_e <- .read_matrix_tsv(.local_path("ispy2_expr"))
ispy2_m <- .numeric_matrix(ispy2_e, "gene")

ispy2_p <- dplyr::bind_rows(.sm_pheno(.local_path("ispy2_sm_a")),
                            .sm_pheno(.local_path("ispy2_sm_b")))

ispy2_key <- .match_ids(colnames(ispy2_m), ispy2_p)
ispy2_p <- .align_pheno(ispy2_p, colnames(ispy2_m), ispy2_key)

.norm_arm <- function(x) {
  key <- gsub("[^a-z0-9]+", "", tolower(x))
  tab <- table(x)
  out <- x
  for (k in unique(key)) {
    lv <- unique(x[key == k])
    if (length(lv) < 2L) next
    keep <- lv[which.max(tab[lv])]
    for (l in setdiff(lv, keep)) {
      out[x == l] <- keep
    }
  }
  out
}

ispy2_p <- ispy2_p %>%
  dplyr::mutate(
    pcr       = suppressWarnings(as.integer(.data$pcr)),
    hr        = suppressWarnings(as.integer(.data$hr)),
    her2      = suppressWarnings(as.integer(.data$her2)),
    subtype   = dplyr::case_when(
      is.na(hr) | is.na(her2) ~ NA_character_,
      hr == 1 & her2 == 0     ~ "HRpos_HER2neg",
      hr == 0 & her2 == 0     ~ "TNBC",
      hr == 1 & her2 == 1     ~ "HRpos_HER2pos",
      hr == 0 & her2 == 1     ~ "HRneg_HER2pos"),
    treatment = .norm_arm(trimws(as.character(.data$arm))))

bt_e <- .read_matrix_tsv(.local_path("brightness_expr"))
bt_m <- .numeric_matrix(bt_e, "gene")

bt_p <- .sm_pheno(.local_path("brightness_sm"))

bt_key <- .match_ids(colnames(bt_m), bt_p)
bt_p <- .align_pheno(bt_p, colnames(bt_m), bt_key)

.pcr01 <- function(x) {
  v <- toupper(trimws(as.character(x)))
  out <- rep(NA_integer_, length(v))
  out[v %in% c("PCR", "1", "YES")] <- 1L
  out[v %in% c("RD", "0", "NO")]   <- 0L
  out
}
bt_p$pcr <- .pcr01(bt_p$pathologic_complete_response)
bt_p$treatment <- trimws(as.character(bt_p$planned_arm_code))

bt_p$subtype <- "TNBC"

hz_p <- .sm_pheno(.local_path("hatzis_sm"))

hz_t <- .sm_table(.local_path("hatzis_sm"))
names(hz_t)[1] <- "probe"
hz_probe <- .numeric_matrix(hz_t, "probe")

local({
  con <- gzfile(.local_path("gpl96_annot"), "rt"); on.exit(close(con))
  gpl_hdr <<- readLines(con, n = 200L, warn = FALSE)
})
n_skip <- which(startsWith(gpl_hdr, "!platform_table_begin"))
gpl <- .vroom_big(readr::read_tsv(.local_path("gpl96_annot"), skip = n_skip,
                                  comment = "!", show_col_types = FALSE,
                                  progress = FALSE))

sym <- gpl[["Gene symbol"]]
names(sym) <- gpl$ID
sym <- sym[!is.na(sym) & nzchar(trimws(sym))]
sym <- sym[!grepl("///", sym, fixed = TRUE)]

keep <- intersect(rownames(hz_probe), names(sym))
hz_sub <- hz_probe[keep, , drop = FALSE]
g <- unname(sym[keep])
rm_ <- rowMeans(hz_sub, na.rm = TRUE)
ord <- order(g, -rm_)
pick <- ord[!duplicated(g[ord])]
hz_m <- hz_sub[pick, , drop = FALSE]
rownames(hz_m) <- g[pick]
hz_m <- hz_m[order(rownames(hz_m)), , drop = FALSE]

hz_key <- .match_ids(colnames(hz_m), hz_p)
hz_p <- .align_pheno(hz_p, colnames(hz_m), hz_key)

hz_p$pcr <- .pcr01(hz_p$pathologic_response_pcr_rd)
hz_p$treatment <- "taxane-anthracycline"
hz_p <- hz_p %>%
  dplyr::mutate(subtype = dplyr::case_when(
    is.na(er_status_ihc) | is.na(her2_status)      ~ NA_character_,
    er_status_ihc == "P" & her2_status == "N"      ~ "HRpos_HER2neg",
    er_status_ihc == "N" & her2_status == "N"      ~ "TNBC",
    er_status_ihc == "P" & her2_status == "P"      ~ "HRpos_HER2pos",
    er_status_ihc == "N" & her2_status == "P"      ~ "HRneg_HER2pos"))

out <- list(
  cohorts = list(
    GSE194040 = list(expr = ispy2_m, pheno = ispy2_p),
    GSE164458 = list(expr = bt_m, pheno = bt_p),
    GSE25066  = list(expr = hz_m, pheno = hz_p)))

saveRDS(out, file.path(DIR_RESULTS, "neoadjuvant_cohorts.rds"))
