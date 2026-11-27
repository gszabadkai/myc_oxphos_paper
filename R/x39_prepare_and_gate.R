# Writes e39_prepare_and_gate.rds: the GSE25066 frame, proliferation scores and the MYC-proliferation gate.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "symbol_map.R"))

PATH_NEO <- paste0(here::here("output", "derived"), "/",
                   "neoadjuvant_cohorts.rds")
PATH_H4  <- paste0(here::here("output", "derived"), "/",
                   "h4_outcome_models.rds")

PATH_E39      <- file.path(DIR_RESULTS, "e39_prepare_and_gate.rds")

COHORTS    <- c("GSE25066", "GSE194040", "GSE164458")
PRIMARY    <- "GSE25066"
PROLIF_SET <- "PROLIF_DISJOINT"

GSVA_MIN_SET     <- 3L
NA_GENE_MAX_FRAC <- 0.05

SUBTYPE_KEEP <- c("HRpos_HER2neg", "TNBC")

ER_PRIMARY   <- "er_status_ihc"
ER_SENSITIVE <- "esr1_status"

.z <- function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)

neo <- readRDS(PATH_NEO)
h4  <- readRDS(PATH_H4)
sd_ <- readRDS(file.path(DIR_RESULTS, "set_definitions.rds"))

PD <- sd_$cov_sets[[PROLIF_SET]]

ph <- neo$cohorts[[PRIMARY]]$pheno
fr <- h4$frames[[PRIMARY]]

D <- ph %>%
  dplyr::transmute(
    sample_id,
    er_primary   = as.character(.data[[ER_PRIMARY]]),
    er_sensitive = as.character(.data[[ER_SENSITIVE]])) %>%
  dplyr::inner_join(fr, by = "sample_id")

MODEL_VARS <- c("pcr", "MYC", "OX", "BUFFER_c", "subtype")
D$in_470 <- stats::complete.cases(D[, MODEL_VARS])
D$in_model <- D$in_470 & D$subtype %in% SUBTYPE_KEEP
D$subtype2 <- factor(ifelse(D$in_model, as.character(D$subtype), NA_character_),
                     levels = SUBTYPE_KEEP)

.impute <- function(M) {
  na_g <- rowSums(is.na(M))
  drop <- na_g > NA_GENE_MAX_FRAC * ncol(M)
  if (any(drop)) {
    M <- M[!drop, , drop = FALSE]
  }
  n_imp <- sum(is.na(M))
  if (n_imp) {
    med <- apply(M, 1L, stats::median, na.rm = TRUE)
    idx <- which(is.na(M), arr.ind = TRUE)
    M[idx] <- med[idx[, "row"]]
  }
  M
}

.score_prolif <- function(cn) {
  M  <- .impute(neo$cohorts[[cn]]$expr)
  .remap  <- .symbol_remap_for(rownames(M), PD)
  present <- intersect(.remap(PD), rownames(M))

  sym  <- rownames(M)
  sets <- list(present)
  names(sets) <- PROLIF_SET
  sets[[".PIN_A"]] <- sym[c(TRUE, FALSE)]
  sets[[".PIN_B"]] <- sym[c(FALSE, TRUE)]

  par <- GSVA::gsvaParam(exprData = M, geneSets = sets, kcdf = "Gaussian",
                         minSize = GSVA_MIN_SET, maxSize = Inf)
  s <- GSVA::gsva(par, verbose = FALSE)
  tibble::tibble(cohort = cn, sample_id = colnames(s),
                 PROLIF_raw = as.numeric(s[PROLIF_SET, ]))
}

PS <- dplyr::bind_rows(lapply(COHORTS, .score_prolif))

PS <- PS %>% dplyr::group_by(cohort) %>%
  dplyr::mutate(PROLIF = .z(PROLIF_raw)) %>% dplyr::ungroup()

GATE <- dplyr::bind_rows(lapply(COHORTS, function(cn) {
  d <- h4$frames[[cn]] %>%
    dplyr::select(sample_id, MYC) %>%
    dplyr::inner_join(PS[PS$cohort == cn, c("sample_id", "PROLIF")],
                      by = "sample_id")
  .rho <- function(a, b) stats::cor(d[[a]], d[[b]], method = "spearman",
                                    use = "complete.obs")
  tibble::tibble(
    cohort = cn, n = nrow(d),
    pair = c("MYC vs PROLIF_DISJOINT"),
    rho  = c(.rho("MYC", "PROLIF")))
}))

saveRDS(list(
  frame        = D,
  prolif       = PS,
  gate         = GATE), PATH_E39)
