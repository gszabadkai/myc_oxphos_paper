# Writes e43_proliferation_coefficient.rds: the m1 fits with the proliferation coefficient and its meta-analysis.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E39 <- file.path(DIR_RESULTS, "e39_prepare_and_gate.rds")
PATH_E41 <- file.path(DIR_RESULTS, "e41_metabric_ladder.rds")
PATH_H4  <- paste0(here::here("output", "derived"), "/",
                   "h4_outcome_models.rds")
PATH_E43 <- file.path(DIR_RESULTS, "e43_proliferation_coefficient.rds")

CI_LEVEL <- 0.95
CRIT     <- stats::qnorm(1 - (1 - CI_LEVEL) / 2)

COHORTS <- c("GSE25066", "GSE194040", "GSE164458")
PRIMARY <- "GSE25066"

SPINE_CANDIDATES <- c("subtype_term", "treatment")

.n_lev   <- function(v) dplyr::n_distinct(v[!is.na(v)])

e39 <- readRDS(PATH_E39)
e41 <- readRDS(PATH_E41)
h4  <- readRDS(PATH_H4)

PS  <- e39$prolif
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
PCR_SETS <- stats::setNames(lapply(COHORTS, function(cn) {
  d <- FR[[cn]]
  if (cn == PRIMARY) d <- d[d$in_model, ]
  d
}), COHORTS)

MB <- e41$frame
MB$subtype_term <- stats::relevel(factor(MB$subtype_pam50), ref = "LumA")
MB_SETS <- list(
  `pooled`             = MB,
  `ER-pos (IHC)`       = MB[!is.na(MB$er_primary)   & MB$er_primary   == "P", ],
  `ER-neg (IHC)`       = MB[!is.na(MB$er_primary)   & MB$er_primary   == "N", ],
  `ER-pos (ER.Expr)`   = MB[MB$er_sensitive == "P", ])

.audit <- function(d, label) {
  tibble::tibble(set = label, term = SPINE_CANDIDATES,
                 n_levels = c(.n_lev(d$subtype_term), .n_lev(d$treatment))) %>%
    dplyr::mutate(constant = n_levels <= 1L)
}
AUDIT <- dplyr::bind_rows(
  dplyr::bind_rows(lapply(COHORTS, function(cn)
    .audit(PCR_SETS[[cn]], cn))),
  dplyr::bind_rows(lapply(names(MB_SETS), function(k)
    .audit(MB_SETS[[k]], paste0("METABRIC / ", k)))))
.spine_for <- function(label) {
  a <- AUDIT[AUDIT$set == label, ]
  a$term[!a$constant]
}

.drop_empty <- function(d, spine) {
  for (v in spine) {
    if (!is.factor(d[[v]])) next
    gone <- setdiff(levels(d[[v]]), unique(as.character(d[[v]])))
    if (length(gone)) {
      d[[v]] <- droplevels(d[[v]])
    }
  }
  d
}

.coef_matrix <- function(fit, label) {
  co <- summary(fit)$coefficients
  se_col <- if (inherits(fit, "coxph")) "se(coef)" else 2L
  tibble::tibble(
    set = label, term = rownames(co),
    estimate = unname(co[, 1]), se = unname(co[, se_col])) %>%
    dplyr::mutate(ci_lo = estimate - CRIT * se,
                  ci_hi = estimate + CRIT * se)
}

FITS <- list()

.fit_m1 <- function(d, label, family, time_var = NULL, event_var = NULL) {
  sp <- .spine_for(label)
  d  <- .drop_empty(d, sp)
  rhs <- c("OX", sp, "PROLIF")
  resp <- if (family == "logistic") "pcr" else
    sprintf("survival::Surv(%s, %s)", time_var, event_var)
  f <- stats::reformulate(rhs, response = resp)
  fit <-
    if (family == "logistic")
      stats::glm(f, data = d, family = stats::binomial())
    else survival::coxph(f, data = d)
  FITS[[label]] <<- fit
  list(coefs = .coef_matrix(fit, label),
       n = if (inherits(fit, "coxph")) fit$n else stats::nobs(fit),
       events = if (inherits(fit, "coxph")) fit$nevent else sum(fit$y == 1))
}

RES <- list()
for (cn in COHORTS)
  RES[[cn]] <- .fit_m1(PCR_SETS[[cn]], cn, "logistic")
for (k in names(MB_SETS))
  RES[[paste0("METABRIC / ", k)]] <-
    .fit_m1(MB_SETS[[k]], paste0("METABRIC / ", k), "cox",
            "bcss_time_years", "bcss_event")

COEFS <- dplyr::bind_rows(lapply(RES, `[[`, "coefs"))
META_INFO <- dplyr::bind_rows(lapply(names(RES), function(k)
  tibble::tibble(set = k, n = RES[[k]]$n, events = RES[[k]]$events)))

PROLIF_TAB <- COEFS %>% dplyr::filter(term %in% c("OX", "PROLIF")) %>%
  dplyr::select(set, term, estimate, ci_lo, ci_hi) %>%
  tidyr::pivot_wider(names_from = term,
                     values_from = c(estimate, ci_lo, ci_hi)) %>%
  dplyr::left_join(META_INFO, by = "set")

.meta <- function(est, se, label) {
  v <- se^2; w <- 1 / v; k <- length(est)
  fe <- sum(w*est)/sum(w); vfe <- 1/sum(w)
  Q  <- sum(w*(est-fe)^2); df <- k - 1
  Cc <- sum(w) - sum(w^2)/sum(w)
  tau2 <- max(0, (Q - df)/Cc)
  ws <- 1/(v + tau2); re <- sum(ws*est)/sum(ws); vre <- 1/sum(ws)
  tibble::tibble(term = label,
    fe_estimate = fe, fe_ci_lo = fe - CRIT*sqrt(vfe),
    fe_ci_hi = fe + CRIT*sqrt(vfe),
    re_estimate = re, re_ci_lo = re - CRIT*sqrt(vre),
    re_ci_hi = re + CRIT*sqrt(vre),
    I2 = 100*max(0, (Q - df)/Q))
}

PCR_COEFS <- COEFS %>% dplyr::filter(set %in% COHORTS)
META <- dplyr::bind_rows(lapply(c("PROLIF"), function(tm) {
  d <- PCR_COEFS[PCR_COEFS$term == tm, ]
  d <- d[match(COHORTS, d$set), ]
  m <- .meta(d$estimate, d$se, tm)
  m
}))

saveRDS(list(
  fits               = FITS,
  prolif_focused     = PROLIF_TAB,
  meta               = META), PATH_E43)
