# Writes tcga_brca_myc_scores.rds: M_a, the stripped Felsher MYC signature scored by GSVA in TCGA-BRCA.
source(here::here("R", "helpers", "v00_setup_packages.R"))

vst <- readRDS(file.path(DIR_RESULTS, "tcga_brca_vst.rds"))
E <- vst$mat

g1 <- readRDS(file.path(DIR_RESULTS, "g1_overlap_audit.rds"))
felsher_stripped <- g1$estimators_stripped$FELSHER

.gsva_score <- function(sets) {
  present <- lapply(sets, function(s) intersect(s, rownames(E)))
  par <- GSVA::gsvaParam(exprData = E, geneSets = present,
                         kcdf = "Gaussian", minSize = 10L, maxSize = Inf)
  s <- GSVA::gsva(par, verbose = FALSE)
  s
}

gsva_myc <- .gsva_score(
  list(FELSHER_stripped = felsher_stripped))

M_a          <- as.numeric(gsva_myc["FELSHER_stripped", ])
names(M_a)     <- colnames(gsva_myc)

est <- tibble::tibble(
  patient  = colnames(E),
  M_a      = M_a
)

myc <- list(
  estimators  = est
)
saveRDS(myc, file.path(DIR_RESULTS, "tcga_brca_myc_scores.rds"))
