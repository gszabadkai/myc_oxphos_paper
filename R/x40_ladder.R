# Writes e40_ladder.rds: the pCR fits of rungs m0 and m1 and their meta-analysis.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E39 <- file.path(DIR_RESULTS, "e39_prepare_and_gate.rds")
PATH_H4  <- paste0(here::here("output", "derived"), "/",
                   "h4_outcome_models.rds")
PATH_E40 <- file.path(DIR_RESULTS, "e40_ladder.rds")

CI_LEVEL <- 0.95
CRIT     <- stats::qnorm(1 - (1 - CI_LEVEL) / 2)

COHORTS <- c("GSE25066", "GSE194040", "GSE164458")
PRIMARY <- "GSE25066"

RUNG_ADDS <- list(m0 = character(0),
                  m1 = "PROLIF")
RUNGS <- names(RUNG_ADDS)

SPINE_CANDIDATES <- c("subtype_term", "treatment")

e39 <- readRDS(PATH_E39)
h4  <- readRDS(PATH_H4)

PS <- e39$prolif
D25 <- e39$frame %>%
  dplyr::left_join(PS[PS$cohort == PRIMARY, c("sample_id", "PROLIF")],
                   by = "sample_id")

FR <- stats::setNames(lapply(COHORTS, function(cn) {
  if (cn == PRIMARY) return(D25)
  h4$frames[[cn]] %>%
    dplyr::left_join(PS[PS$cohort == cn, c("sample_id", "PROLIF")],
                     by = "sample_id")
}), COHORTS)

for (cn in COHORTS) {
  FR[[cn]]$subtype_term <- if (cn == PRIMARY) FR[[cn]]$subtype2 else
    factor(FR[[cn]]$subtype)
}

.n_lev <- function(v) dplyr::n_distinct(v[!is.na(v)])

AUDIT <- dplyr::bind_rows(lapply(COHORTS, function(cn) {
  d <- FR[[cn]]
  if (cn == PRIMARY) d <- d[d$in_model, ]
  tibble::tibble(cohort = cn,
                 term = c(SPINE_CANDIDATES),
                 n_levels = c(.n_lev(d$subtype_term),
                              .n_lev(d$treatment))) %>%
    dplyr::mutate(constant = n_levels <= 1L)
}))

.spine_for <- function(cn) {
  a <- AUDIT[AUDIT$cohort == cn & AUDIT$term %in% SPINE_CANDIDATES, ]
  a$term[!a$constant]
}

.tidy_ox <- function(fit, cohort, rung, n, events = NA_integer_) {
  co <- summary(fit)$coefficients
  est <- co["OX", 1]
  se  <- if (inherits(fit, "coxph")) co["OX", "se(coef)"] else co["OX", 2]
  tibble::tibble(
    cohort = cohort, rung = rung,
    n = n, events = events,
    estimate = est, se = se,
    ci_lo = est - CRIT * se, ci_hi = est + CRIT * se)
}

.meta <- function(est, se, label) {
  v <- se^2; w <- 1 / v; k <- length(est)
  fe <- sum(w*est)/sum(w); vfe <- 1/sum(w)
  Q  <- sum(w*(est-fe)^2); df <- k - 1
  Cc <- sum(w) - sum(w^2)/sum(w)
  tau2 <- max(0, (Q - df)/Cc)
  ws <- 1/(v + tau2); re <- sum(ws*est)/sum(ws); vre <- 1/sum(ws)
  tibble::tibble(rung = label,
    fe_estimate = fe, fe_ci_lo = fe - CRIT*sqrt(vfe),
    fe_ci_hi = fe + CRIT*sqrt(vfe),
    re_estimate = re, re_ci_lo = re - CRIT*sqrt(vre),
    re_ci_hi = re + CRIT*sqrt(vre),
    I2 = 100*max(0, (Q - df)/Q))
}

PCR <- dplyr::bind_rows(lapply(COHORTS, function(cn) {
  d <- FR[[cn]]
  if (cn == PRIMARY) d <- d[d$in_model, ]
  sp <- .spine_for(cn)
  dplyr::bind_rows(lapply(RUNGS, function(rg) {
    rhs <- c("OX", sp, RUNG_ADDS[[rg]])
    f   <- stats::reformulate(rhs, response = "pcr")
    fit <- stats::glm(f, data = d, family = stats::binomial())
    .tidy_ox(fit, cn, rg, n = stats::nobs(fit),
             events = sum(fit$y == 1))
  }))
}))

META <- dplyr::bind_rows(lapply(RUNGS, function(rg) {
  d <- PCR[PCR$rung == rg, ]
  m <- .meta(d$estimate, d$se, rg)
  m
}))

saveRDS(list(
  pcr           = PCR,
  meta          = META), PATH_E40)
