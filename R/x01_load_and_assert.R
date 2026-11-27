# Writes frames.rds: the TCGA and SCAN-B covariate frames.
source(here::here("R", "helpers", "x00_setup_packages.R"))

tcga_mito  <- readRDS(PATH_TCGA_MITO)
tcga_cov   <- readRDS(PATH_TCGA_COV)$covariates
scanb_ph   <- readRDS(PATH_SCANB_PHENO)

pat <- colnames(tcga_mito$gsva_arms)

.PAM50_LEVELS <- c("LumA", "LumB", "HER2", "Basal", "Normal")
.harmonise_pam50 <- function(x) {
  y <- sub("^BRCA_", "", as.character(x))
  y <- ifelse(y == "Her2", "HER2", y)
  y[y %in% c("NA", "", "Unclassified")] <- NA_character_
  factor(y, levels = .PAM50_LEVELS)
}

frame_tcga <- tibble::tibble(
  cohort    = "TCGA",
  sample_id = pat,
  PAM50     = .harmonise_pam50(tcga_cov$PAM50[match(pat, tcga_cov$patient)]),
  ER        = factor(dplyr::recode(tcga_cov$er_call[match(pat, tcga_cov$patient)],
                                   Positive = "ERpos", Negative = "ERneg",
                                   .default = NA_character_),
                     levels = c("ERpos", "ERneg")),
  purity    = tcga_cov$purity[match(pat, tcga_cov$patient)],
  leuko     = tcga_cov$leukocyte_fraction[match(pat, tcga_cov$patient)],
  age       = NA_real_,
  grade     = NA_character_)

sp <- scanb_ph$pheno
frame_scanb <- tibble::tibble(
  cohort    = "SCAN-B",
  sample_id = sp$sample_id,
  PAM50     = .harmonise_pam50(sp$PAM50),
  ER        = factor(dplyr::recode(as.character(sp$er_call),
                                   `1` = "ERpos", `0` = "ERneg",
                                   .default = NA_character_),
                     levels = c("ERpos", "ERneg")),
  purity    = NA_real_,
  leuko     = NA_real_,
  age       = sp$age,
  grade     = as.character(sp$NHG))

frames <- dplyr::bind_rows(frame_tcga, frame_scanb) %>%
  dplyr::mutate(cohort = factor(cohort, levels = c("TCGA", "SCAN-B")))

out <- list(
  frames = frames)

saveRDS(out, file.path(DIR_RESULTS, "frames.rds"))
