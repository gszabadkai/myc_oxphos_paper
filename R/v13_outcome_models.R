# Writes h4_outcome_models.rds: per-cohort frames of pCR, subtype, treatment and the MYC, OXPHOS and BUFFER scores.
source(here::here("R", "helpers", "v00_setup_packages.R"))
source(here::here("R", "helpers", "symbol_map.R"))

ARM_PRIMARY   <- "OXPHOS subunits"
MYC_SET_NAME  <- "Felsher M-a"
GSVA_MIN_SET  <- 3L

NA_GENE_MAX_FRAC <- 0.05

COHORTS <- c("GSE194040", "GSE164458", "GSE25066")

neo <- readRDS(file.path(DIR_RESULTS, "neoadjuvant_cohorts.rds"))
gs  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
g1  <- readRDS(file.path(DIR_RESULTS, "g1_overlap_audit.rds"))

SETS_FULL <- list(gs$arm_sets[[ARM_PRIMARY]],
                  g1$estimators_stripped$FELSHER)
names(SETS_FULL) <- c(ARM_PRIMARY, MYC_SET_NAME)

.impute <- function(M) {
  na_g <- rowSums(is.na(M))
  drop <- na_g > NA_GENE_MAX_FRAC * ncol(M)
  if (any(drop)) {
    M <- M[!drop, , drop = FALSE]
  }
  n_imp <- sum(is.na(M))
  if (n_imp) {
    med <- apply(M, 1, stats::median, na.rm = TRUE)
    idx <- which(is.na(M), arr.ind = TRUE)
    M[idx] <- med[idx[, "row"]]
  }
  M
}

.score_cohort <- function(cn) {
  M <- .impute(neo$cohorts[[cn]]$expr)
  .remap  <- .symbol_remap_for(rownames(M), unlist(SETS_FULL, use.names = FALSE))
  present <- lapply(SETS_FULL, function(g) intersect(.remap(g), rownames(M)))
  sets <- c(present)
  sym <- rownames(M)
  sets[[".PIN_A"]] <- sym[c(TRUE, FALSE)]
  sets[[".PIN_B"]] <- sym[c(FALSE, TRUE)]

  par <- GSVA::gsvaParam(exprData = M, geneSets = sets, kcdf = "Gaussian",
                         minSize = GSVA_MIN_SET, maxSize = Inf)
  s <- GSVA::gsva(par, verbose = FALSE)
  wanted <- setdiff(names(sets), c(".PIN_A", ".PIN_B"))
  list(scores = s[wanted, , drop = FALSE], expr = M)
}

SC <- lapply(stats::setNames(COHORTS, COHORTS), function(cn) {
  .score_cohort(cn)
})

.z <- function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)

.build <- function(cn, suffix = "") {
  s <- SC[[cn]]$scores
  M <- SC[[cn]]$expr
  p <- neo$cohorts[[cn]]$pheno

  key <- function(nm) paste0(nm, suffix)
  mcl1 <- as.numeric(M["MCL1", ])
  bcl  <- as.numeric(M["BCL2L1", ])

  d <- tibble::tibble(
    cohort    = cn,
    sample_id = p$sample_id,
    pcr       = p$pcr,
    subtype   = p$subtype,
    treatment = p$treatment,
    MYC       = .z(as.numeric(s[key(MYC_SET_NAME), ])),
    OX        = .z(as.numeric(s[key(ARM_PRIMARY), ])),
    BUFFER_c  = (.z(mcl1) + .z(bcl)) / 2)
  d
}

D  <- lapply(stats::setNames(COHORTS, COHORTS), .build)

out <- list(
  frames = D)

saveRDS(out, file.path(DIR_RESULTS, "h4_outcome_models.rds"))
