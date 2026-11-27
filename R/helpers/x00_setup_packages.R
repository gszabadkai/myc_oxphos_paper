# Attaches packages and sets the paths and constants of the exploratory scripts.
.pkg_core <- c("dplyr")

suppressPackageStartupMessages(
  invisible(lapply(.pkg_core, library, character.only = TRUE)))

DIR_DATA    <- here::here("data")
DIR_RESULTS <- here::here("output", "derived")
DIR_TABLES  <- here::here("output", "derived", "tables")
DIR_FIGURES <- here::here("output", "derived", "figures")

DIR_SNAP <- here::here("output", "derived")

PATH_TCGA_VST    <- file.path(DIR_SNAP, "tcga_brca_vst.rds")
PATH_TCGA_LINEAR <- file.path(DIR_SNAP, "tcga_brca_linear.rds")
PATH_TCGA_MITO   <- file.path(DIR_SNAP, "tcga_brca_mito_scores.rds")
PATH_TCGA_COV    <- file.path(DIR_SNAP, "tcga_brca_covariates.rds")
PATH_SCANB_VST    <- file.path(DIR_SNAP, "scanb_vst.rds")
PATH_SCANB_LINEAR <- file.path(DIR_SNAP, "scanb_linear.rds")
PATH_SCANB_PHENO  <- file.path(DIR_SNAP, "scanb_pheno.rds")
PATH_G1           <- file.path(DIR_SNAP, "g1_overlap_audit.rds")

PATH_MITOCARTA <- here::here("data", "external", "mitocarta_human", "Human.MitoCarta3.0.xls")
PATH_COLLECTRI <- here::here("data", "collectri_human", "collectri_human_omnipath_myc.tsv")

DIR_CELLDEATH  <- here::here("data", "genesets_celldeath_human")
PATH_CDC       <- file.path(DIR_CELLDEATH, "cell_death_genes_consolidated.csv")

DIR_MYCSETS    <- here::here("data", "genesets_myc_human")
PATH_MYC_GMX   <- file.path(DIR_MYCSETS, "myc_signature_genesets.gmx")

.ensure_dir <- function(p) {
  if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  invisible(p)
}
invisible(lapply(c(DIR_RESULTS, DIR_TABLES, DIR_FIGURES),
                 .ensure_dir))

PROJECT_SEED <- 20260831L

MYC_REF          <- "FELSHER__MITOSTRIP"

.rho <- function(x, y) suppressWarnings(
  stats::cor(x, y, method = "spearman", use = "pairwise.complete.obs"))

MIN_SET_GENES <- 3L
MIN_SCORE_N   <- 5L
