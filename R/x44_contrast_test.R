# Writes e44_contrast_test.rds: the proliferation-minus-OXPHOS contrast per cohort and pooled.
source(here::here("R", "helpers", "x00_setup_packages.R"))

suppressPackageStartupMessages({
  library(survival)
})

PATH_E43 <- file.path(DIR_RESULTS, "e43_proliferation_coefficient.rds")
PATH_E44 <- file.path(DIR_RESULTS, "e44_contrast_test.rds")

CI_LEVEL <- 0.95
CRIT     <- stats::qnorm(1 - (1 - CI_LEVEL) / 2)

TERM_A <- "PROLIF"
TERM_B <- "OX"

PCR_COHORTS <- c("GSE25066", "GSE194040", "GSE164458")
MB_PRIMARY  <- "METABRIC / ER-pos (IHC)"
MB_SETS     <- c("METABRIC / pooled", MB_PRIMARY,
                 "METABRIC / ER-pos (ER.Expr)",
                 "METABRIC / ER-neg (IHC)")

e43 <- readRDS(PATH_E43)
FITS <- e43$fits

.linear_contrast <- function(fit, terms, L, label) {
  b  <- stats::coef(fit)[terms]
  V  <- stats::vcov(fit)[terms, terms, drop = FALSE]
  est <- as.numeric(L %*% b)
  var <- as.numeric(L %*% V %*% t(L))
  se  <- sqrt(var)
  tibble::tibble(
    set = label,
    delta = est, se = se,
    ci_lo = est - CRIT * se, ci_hi = est + CRIT * se)
}

CONTRASTS <- dplyr::bind_rows(lapply(names(FITS), function(k)
  .linear_contrast(FITS[[k]], c(TERM_A, TERM_B), matrix(c(1, -1), nrow = 1), k)))
CONTRASTS <- CONTRASTS %>%
  dplyr::mutate(scale = ifelse(set %in% PCR_COHORTS, "log odds ratio",
                               "log hazard ratio"))

PCR <- CONTRASTS %>% dplyr::filter(set %in% PCR_COHORTS) %>%
  dplyr::arrange(match(set, PCR_COHORTS))
MB <- CONTRASTS %>% dplyr::filter(set %in% MB_SETS) %>%
  dplyr::arrange(match(set, MB_SETS))

.meta <- function(est, se, label) {
  v <- se^2; w <- 1 / v; k <- length(est)
  fe <- sum(w*est)/sum(w); vfe <- 1/sum(w)
  Q  <- sum(w*(est-fe)^2); df <- k - 1
  Cc <- sum(w) - sum(w^2)/sum(w)
  tau2 <- max(0, (Q - df)/Cc)
  ws <- 1/(v + tau2); re <- sum(ws*est)/sum(ws); vre <- 1/sum(ws)
  tibble::tibble(quantity = label,
    fe_estimate = fe, fe_ci_lo = fe - CRIT*sqrt(vfe),
    fe_ci_hi = fe + CRIT*sqrt(vfe),
    re_estimate = re, re_ci_lo = re - CRIT*sqrt(vre),
    re_ci_hi = re + CRIT*sqrt(vre),
    I2 = 100*max(0, (Q - df)/Q))
}

META <- .meta(PCR$delta, PCR$se, "delta = PROLIF - OX, pCR")

saveRDS(list(
  pcr              = PCR,
  metabric         = MB,
  meta             = META), PATH_E44)
