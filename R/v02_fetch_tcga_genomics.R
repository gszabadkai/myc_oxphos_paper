# Writes tcga_brca_genomics.rds: TCGA-BRCA ABSOLUTE purity and leukocyte fraction per patient.
source(here::here("R", "helpers", "v00_setup_packages.R"))
suppressPackageStartupMessages(library(data.table))

DIR_PCA <- file.path(DIR_DATA, "external", "tcga_pancanatlas")

PATH_ABS   <- file.path(DIR_PCA, "TCGA_mastercalls.abs_tables_JSedit.fixed.txt")
PATH_LEUK  <- file.path(DIR_PCA, "TCGA_all_leuk_estimate.masked.20170107.tsv")

.patient_of <- function(bc) {
  vapply(strsplit(bc, "-"), function(p) paste(p[1:3], collapse = "-"), character(1))
}
.stype_of <- function(bc) {
  substr(vapply(strsplit(bc, "-"), `[`, character(1), 4), 1, 2)
}

vst <- readRDS(file.path(DIR_RESULTS, "tcga_brca_vst.rds"))
brca_patients <- colnames(vst$mat)

abs_tab <- data.table::fread(PATH_ABS, sep = "\t", header = TRUE,
                             showProgress = FALSE)
data.table::setnames(abs_tab, make.names(names(abs_tab)))
abs_tab[, patient := .patient_of(sample)]
abs_tab[, stype   := .stype_of(sample)]
abs_brca <- abs_tab[stype == "01" & patient %in% brca_patients]
abs_brca <- abs_brca[!duplicated(patient)]

purity <- tibble::tibble(patient = brca_patients) %>%
  dplyr::left_join(
    tibble::as_tibble(abs_brca[, .(patient, purity)]),
    by = "patient"
  )

leuk <- data.table::fread(PATH_LEUK, sep = "\t", header = FALSE,
                          col.names = c("cancer_type", "aliquot", "leuk_frac"),
                          showProgress = FALSE)
leuk[, patient := .patient_of(aliquot)]
leuk[, stype   := .stype_of(aliquot)]
leuk_brca <- leuk[stype == "01" & patient %in% brca_patients]
leuk_p <- leuk_brca[, .(leukocyte_fraction = mean(leuk_frac, na.rm = TRUE)),
                    by = patient]

leukocyte <- tibble::tibble(patient = brca_patients) %>%
  dplyr::left_join(tibble::as_tibble(leuk_p), by = "patient")

genomics <- list(
  purity      = purity,
  leukocyte   = leukocyte
)
saveRDS(genomics, file.path(DIR_RESULTS, "tcga_brca_genomics.rds"))
