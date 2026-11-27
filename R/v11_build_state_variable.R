# Writes state_definition.rds: the frozen MYC x OXPHOS x BUFFER state constructor and the TCGA state inputs.
source(here::here("R", "helpers", "v00_setup_packages.R"))

STATE_LEVELS <- c(
  "MYC_low",
  "MYC_high_OXPHOS_low",
  "MYC_high_OXPHOS_high_unbuffered",
  "MYC_high_OXPHOS_high_buffered"
)

MYC_ESTIMATOR <- "M_a"
ARM_PRIMARY   <- "OXPHOS subunits"
INSTRUMENTS   <- c("gsva", "mitopps")

mito <- readRDS(file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
myc  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_myc_scores.rds"))$estimators
cov  <- readRDS(file.path(DIR_RESULTS, "tcga_brca_covariates.rds"))$covariates
bc   <- readRDS(file.path(DIR_RESULTS, "block_c_models.rds"))

pat <- colnames(mito$gsva_arms)

build_state <- function(myc, oxphos, buffer,
                        state_levels = c(
                          "MYC_low",
                          "MYC_high_OXPHOS_low",
                          "MYC_high_OXPHOS_high_unbuffered",
                          "MYC_high_OXPHOS_high_buffered")) {
  if (!is.numeric(myc) || !is.numeric(oxphos)) {
    stop("myc and oxphos must be numeric cohort-relative scores", call. = FALSE)
  }
  if (!is.logical(buffer)) {
    stop("buffer must be logical (TRUE = buffered)", call. = FALSE)
  }
  n <- length(myc)
  if (length(oxphos) != n || length(buffer) != n) {
    stop("myc, oxphos and buffer must be the same length", call. = FALSE)
  }
  if (length(state_levels) != 4L) {
    stop("state_levels must have exactly 4 levels", call. = FALSE)
  }

  ok <- !is.na(myc) & !is.na(oxphos) & !is.na(buffer)
  out <- rep(NA_character_, n)
  if (!any(ok)) return(factor(out, levels = state_levels))

  myc_high <- ok & myc    > stats::median(myc[ok])
  ox_high  <- ok & oxphos > stats::median(oxphos[ok])

  out[ok & !myc_high]                          <- state_levels[1]
  out[ok &  myc_high & !ox_high]               <- state_levels[2]
  out[ok &  myc_high &  ox_high & !buffer]     <- state_levels[3]
  out[ok &  myc_high &  ox_high &  buffer]     <- state_levels[4]

  factor(out, levels = state_levels)
}

environment(build_state)            <- baseenv()

D <- tibble::tibble(patient = pat) %>%
  dplyr::left_join(dplyr::select(cov, patient, BUFFER),
                   by = "patient") %>%
  dplyr::left_join(dplyr::select(myc, patient, dplyr::all_of(MYC_ESTIMATOR)),
                   by = "patient")

Z <- bc$zscale
.apply_z <- function(v, key) {
  k <- Z[[key]]; (v - k[["mean"]]) / k[["sd"]]
}
D$MYC <- .apply_z(D[[MYC_ESTIMATOR]], MYC_ESTIMATOR)
for (ins in INSTRUMENTS) {
  m <- mito[[paste0(ins, "_arms")]]
  D[[paste0("OX_", ins)]] <- .apply_z(
    as.numeric(m[ARM_PRIMARY, D$patient]),
    paste(ins, ARM_PRIMARY, sep = "|"))
}

D$BUFFER_gistic <- D$BUFFER

frozen <- list(
  build_state            = build_state,
  spec = list(
    levels          = STATE_LEVELS),
  tcga = list(
    state = dplyr::select(D, patient, MYC, dplyr::starts_with("OX_"),
                          BUFFER_gistic)))

saveRDS(frozen, file.path(DIR_RESULTS, "state_definition.rds"))
