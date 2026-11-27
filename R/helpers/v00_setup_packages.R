# Attaches packages and sets the paths and constants of the validation scripts.
.pkg_core <- c(
  "dplyr"
)

suppressPackageStartupMessages(
  invisible(lapply(.pkg_core, library, character.only = TRUE))
)

PROJECT_SEED <- 20260827L

DIR_DATA    <- here::here("data")
DIR_RESULTS <- here::here("output", "derived")

PATH_MITOCARTA <- here::here("data", "external", "mitocarta_human", "Human.MitoCarta3.0.xls")
PATH_COLLECTRI <- here::here("data", "collectri_human", "collectri_human_omnipath_myc.tsv")
PATH_FELSHER   <- here::here("data", "genesets_from_library_human",
                             "felsher_integrative_signature.csv")

DIR_GISTIC_RAW <- here::here("data", "external", "gistic_tcga_brca")

PATH_GISTIC_ISAR <- file.path(DIR_GISTIC_RAW,
                              "ISAR_GISTIC.all_thresholded.by_genes.txt.gz")

PATH_GDC_BRCA_CASES <- here::here("data", "tcga_clinical",
                                  "gdc_brca_cases_2026-08-28.tsv")
PATH_TCGA_CLINICAL  <- here::here("data", "tcga_clinical",
                                  "tcga_brca_clinical_snapshot_2026-08-28.tsv")

.ensure_dir <- function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  invisible(p)
}

invisible(lapply(c(DIR_RESULTS), .ensure_dir))

G2_THRESHOLDS <- tibble::tribble(
  ~gene,     ~direction, ~primary_rule, ~role,
  "MYC",     "gain",     "eq2",         "exposure",
  "MCL1",    "gain",     "eq2",         "partner_replication",
  "BCL2L1",  "gain",     "ge1",         "partner_novel",
  "BBC3",    "loss",     "le_neg1",     "partner_novel",
  "BAX",     "loss",     "le_neg1",     "regional_control"
)
