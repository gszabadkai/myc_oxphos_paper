# Writes tcga_brca_covariates.rds: the TCGA-BRCA covariate table.
source(here::here("R", "helpers", "v00_setup_packages.R"))
suppressPackageStartupMessages(library(data.table))

PATH_ALIQUOTS <- here::here("data", "tcga_clinical",
                            "gdc_brca_rnaseq_aliquots_2026-08-28.tsv")

vst <- readRDS(file.path(DIR_RESULTS, "tcga_brca_vst.rds"))
sample_map <- vst$sample_map
patients   <- colnames(vst$mat)

cov <- tibble::tibble(patient = patients) %>%
  dplyr::left_join(sample_map, by = "patient")

ali <- data.table::fread(PATH_ALIQUOTS, sep = "\t", header = TRUE,
                         showProgress = FALSE)

cov <- cov %>%
  dplyr::left_join(tibble::as_tibble(ali[, .(sample_id, plate)]),
                   by = "sample_id")

gpath <- file.path(DIR_RESULTS, "tcga_brca_genomics.rds")
gen <- readRDS(gpath)

cov <- cov %>%
  dplyr::left_join(gen$purity,     by = "patient") %>%
  dplyr::left_join(gen$leukocyte,  by = "patient")

G2_GENES <- c("MCL1", "BCL2L1")

.read_gistic_subset <- function(cmd) {
  dt <- data.table::fread(cmd = cmd, sep = "\t", header = TRUE, showProgress = FALSE)
  data.table::setnames(dt, 1:3, c("gene_symbol", "locus_id", "cytoband"))
  bc  <- setdiff(names(dt), c("gene_symbol", "locus_id", "cytoband"))
  pat <- vapply(strsplit(bc, "-"), function(p) paste(p[1:3], collapse = "-"),
                character(1))
  sty <- substr(vapply(strsplit(bc, "-"), `[`, character(1), 4), 1, 2)
  keep <- bc[sty == "01" & pat %in% patients]
  kpat <- vapply(strsplit(keep, "-"), function(p) paste(p[1:3], collapse = "-"),
                 character(1))
  sub <- dt[gene_symbol %in% G2_GENES, c("gene_symbol", keep), with = FALSE]
  m <- as.matrix(sub[, keep, with = FALSE]); storage.mode(m) <- "integer"
  rownames(m) <- sub$gene_symbol; colnames(m) <- kpat
  m
}

g_isar <- .read_gistic_subset(
  cmd = paste("gzip -dc", shQuote(PATH_GISTIC_ISAR)))

.cnv_col <- function(m, gene) {
  v <- rep(NA_integer_, length(patients)); names(v) <- patients
  present <- intersect(patients, colnames(m))
  v[present] <- m[gene, present]
  unname(v)
}
for (g in G2_GENES) {
  cov[[paste0("cnv_", g)]]    <- .cnv_col(g_isar, g)
}

cov <- cov %>%
  dplyr::mutate(
    buffer_MCL1   = cnv_MCL1   ==  2L,
    buffer_BCL2L1 = cnv_BCL2L1 >=  1L,
    BUFFER = dplyr::case_when(
      is.na(buffer_MCL1) & is.na(buffer_BCL2L1) ~ NA,
      (!is.na(buffer_MCL1) & buffer_MCL1) |
        (!is.na(buffer_BCL2L1) & buffer_BCL2L1) ~ TRUE,
      TRUE ~ FALSE
    )
  )

clin <- readr::read_tsv(PATH_TCGA_CLINICAL, show_col_types = FALSE, na = "NA")
.clean_rec <- function(x) ifelse(x %in% c("Positive", "Negative"), x, NA_character_)

clin <- clin %>%
  dplyr::transmute(
    patient  = patient_barcode,
    PAM50    = dplyr::na_if(PAM50_SUBTYPE, "NA"),
    er_call  = .clean_rec(ER_STATUS_BY_IHC)
  )
cov <- dplyr::left_join(cov, clin, by = "patient")

saveRDS(list(covariates = cov),
        file.path(DIR_RESULTS, "tcga_brca_covariates.rds"))
