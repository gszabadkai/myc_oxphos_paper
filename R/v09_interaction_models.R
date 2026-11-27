# Writes block_c_models.rds: the z-scaling constants of M_a and the mitochondrial arms on the Block C tumours.
source(here::here("R", "helpers", "v00_setup_packages.R"))

INSTRUMENTS   <- c("gsva", "mitopps")

BLOCK_C_VARS  <- c("purity", "leukocyte_fraction", "PAM50", "plate")

mito <- readRDS(file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
myc  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_myc_scores.rds"))$estimators
cov  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_covariates.rds"))$covariates

SCORES <- list(gsva = mito$gsva_arms, mitopps = mito$mitopps_arms)

ARMS_ALL  <- rownames(SCORES$gsva)

pat <- colnames(SCORES$gsva)

D <- tibble::tibble(patient = pat) %>%
  dplyr::left_join(dplyr::select(cov, patient, purity, leukocyte_fraction,
                                 PAM50, plate),
                   by = "patient") %>%
  dplyr::left_join(dplyr::select(myc, patient, M_a), by = "patient")

SETS <- list(
  M1 = stats::complete.cases(D[, BLOCK_C_VARS])
)

Z_REF <- SETS$M1
ZSCALE <- list()
for (nm in c("M_a")) {
  ZSCALE[[nm]] <- c(mean = mean(D[[nm]][Z_REF]), sd = stats::sd(D[[nm]][Z_REF]))
}
for (ins in INSTRUMENTS) {
  for (a in ARMS_ALL) {
    v <- as.numeric(SCORES[[ins]][a, pat])
    ZSCALE[[paste(ins, a, sep = "|")]] <- c(mean = mean(v[Z_REF]),
                                            sd = stats::sd(v[Z_REF]))
  }
}

out <- list(
  zscale       = ZSCALE
)

saveRDS(out, file.path(DIR_RESULTS, "block_c_models.rds"))
