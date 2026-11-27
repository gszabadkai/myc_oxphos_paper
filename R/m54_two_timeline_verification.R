# Writes two_timeline_verification.rds: the priming-ratio line, the arm nulls and the genotype x OXPHOS coupling.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

NSET    <- 2000L
NBIN    <- 20L
NPERM   <- 5000L
TARGET  <- "Bbc3:Bcl2l1"

ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
pa  <- readRDS(here::here("output", "derived", "priming_arm_teb.rds"))
ss  <- readRDS(here::here("output", "derived", "substrate_specificity_tradeoff.rds"))
gm  <- readRDS(here::here("output", "derived", "gate_model_verification.rds"))
gmt <- fgsea::gmtPathways(here::here("data", "genesets_from_library",
                                     "mammary_mito_myc_metab_v1_mouse.gmt"))

CONTRASTS <- c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw",
               "interaction_raw")
D <- lapply(ir[CONTRASTS], as.data.frame)
universe_all <- rownames(D$interaction_raw)

V  <- function(k, col = "log2FoldChange") stats::setNames(D[[k]][[col]], universe_all)
tn <- V("timepoint_neg_raw"); tp  <- V("timepoint_pos_raw")
it <- V("interaction_raw")
bm <- V("myc_6W_raw", "baseMean")

pr <- as.data.frame(pa$priming)

fit_origin <- function(d) stats::lm(d12 ~ 0 + d6, data = d)
others <- pr[pr$pair != TARGET, ]
tgt    <- pr[pr$pair == TARGET, ]
m8     <- fit_origin(others); s8 <- summary(m8)
pi8    <- stats::predict(m8, newdata = tgt, interval = "prediction", level = 0.95)

o7  <- others[others$pro != "Bbc3", ]
m7  <- fit_origin(o7)
pi7 <- stats::predict(m7, newdata = tgt, interval = "prediction", level = 0.95)

ratio_line <- tibble::tibble(
  comparator   = c("the other eight ratios", "the seven that are not a PUMA ratio"),
  n_ratios     = c(nrow(others), nrow(o7)),
  slope        = c(unname(stats::coef(m8)[1]), unname(stats::coef(m7)[1])),
  slope_se     = c(s8$coefficients[1, 2], summary(m7)$coefficients[1, 2]),
  sigma        = c(s8$sigma, summary(m7)$sigma),
  df_resid     = c(m8$df.residual, m7$df.residual),
  r2_pearson   = c(stats::cor(others$d6, others$d12)^2, stats::cor(o7$d6, o7$d12)^2),
  r2_uncentred = c(s8$r.squared, summary(m7)$r.squared),
  target_d6    = tgt$d6, target_d12 = tgt$d12,
  target_pred  = c(pi8[1, "fit"], pi7[1, "fit"]),
  target_resid = c(tgt$d12 - pi8[1, "fit"], tgt$d12 - pi7[1, "fit"]),
  target_resid_in_sigma = c((tgt$d12 - pi8[1, "fit"]) / s8$sigma,
                            (tgt$d12 - pi7[1, "fit"]) / summary(m7)$sigma),
  pi_lwr = c(pi8[1, "lwr"], pi7[1, "lwr"]), pi_upr = c(pi8[1, "upr"], pi7[1, "upr"]),
  target_inside_pi = c(tgt$d12 > pi8[1, "lwr"] & tgt$d12 < pi8[1, "upr"],
                       tgt$d12 > pi7[1, "lwr"] & tgt$d12 < pi7[1, "upr"]))

arms_def    <- as.data.frame(ss$defs$arms)
prolif_sets <- ss$defs$prolif_sets

ens_set  <- function(syms) { e <- recon_to_ensembl(syms, universe_all); e[!is.na(e)] }
set_mean <- function(v, e) if (length(e)) mean(v[e], na.rm = TRUE) else NA_real_

arm_ens <- c(stats::setNames(lapply(arms_def$set, function(s) ens_set(gmt[[s]])), arms_def$arm),
             list("PROLIF_* pooled" = ens_set(unique(unlist(gmt[prolif_sets])))))

expressed <- names(bm)[is.finite(bm) & bm > 0 & is.finite(tn[names(bm)])]
bin_of <- cut(rank(bm[expressed], ties.method = "first"), breaks = NBIN, labels = FALSE)
by_bin <- split(expressed, bin_of)
draw_matched <- function(e) {
  b <- bin_of[match(e, expressed)]
  b <- b[!is.na(b)]
  unlist(lapply(split(b, b), function(k)
    sample(by_bin[[as.character(k[1])]], length(k), replace = TRUE)), use.names = FALSE)
}

set.seed(54)
arm_null <- dplyr::bind_rows(lapply(names(arm_ens), function(a) {
  e   <- arm_ens[[a]][arm_ens[[a]] %in% expressed]
  obs <- c(set_mean(tn, e), set_mean(tp, e), set_mean(it, e))
  nul <- vapply(seq_len(NSET), function(i) {
    r <- draw_matched(e)
    c(set_mean(tn, r), set_mean(tp, r), set_mean(it, r))
  }, numeric(3))
  tibble::tibble(
    arm = a, n_matched = length(e),
    obs_wt  = obs[1], null_med_wt  = stats::median(nul[1, ]), pct_wt  = 100 * mean(nul[1, ] < obs[1]),
    obs_myc = obs[2], null_med_myc = stats::median(nul[2, ]), pct_myc = 100 * mean(nul[2, ] < obs[2]),
    obs_int = obs[3], null_med_int = stats::median(nul[3, ]), pct_int = 100 * mean(nul[3, ] < obs[3]),
    null_int_lo = unname(stats::quantile(nul[3, ], 0.025)),
    null_int_hi = unname(stats::quantile(nul[3, ], 0.975)))
}))

S   <- gm$scores
ax  <- as.data.frame(pa$axis_scores)

Z     <- function(x) as.numeric(scale(x))
y_log <- S$Y$PUMA
y_z   <- Z(y_log)
AXES  <- list(ox_ppd = S$X$ox_ppd)

coupling_interaction <- dplyr::bind_rows(lapply(names(AXES), function(an) {
  az <- Z(AXES[[an]])
  d  <- data.frame(y = y_z, m = S$myc, a = az, epi = S$epi, imm = S$imm)
  dplyr::bind_rows(lapply(c("epi + imm"), function(cv) {
    mdl <- stats::lm(y ~ m * a + epi + imm, d)
    s <- summary(mdl)$coefficients
    tibble::tibble(axis = an, covariates = cv, interaction = s["mpos:a", 1],
                   se = s["mpos:a", 2], p = s["mpos:a", 4], df_resid = mdl$df.residual)
  }))
}))

perm_int <- function(az, covars) {
  d <- data.frame(y = y_z, m = S$myc, a = az, epi = S$epi, imm = S$imm)
  f <- if (covars) y ~ m * a + epi + imm else y ~ m * a
  obs <- summary(stats::lm(f, d))$coefficients["mpos:a", 1]
  set.seed(54)
  nul <- vapply(seq_len(NPERM), function(i) {
    dd <- d
    for (tv in levels(S$tp)) { k <- which(S$tp == tv); dd$a[k] <- sample(dd$a[k]) }
    summary(stats::lm(f, dd))$coefficients["mpos:a", 1]
  }, numeric(1))
  c(observed = obs, null_median = stats::median(nul),
    percentile = 100 * mean(nul < obs), p_emp = mean(nul >= obs))
}
coupling_perm <- dplyr::bind_rows(lapply(c("epi + imm"), function(cv) {
  v <- perm_int(Z(AXES$ox_ppd), cv != "none")
  tibble::tibble(axis = "ox_ppd", covariates = cv, n_perm = NPERM,
                 observed = v[["observed"]], null_median = v[["null_median"]],
                 percentile = v[["percentile"]], p_emp = v[["p_emp"]])
}))

az_ox <- Z(AXES$ox_ppd)
d_ox  <- data.frame(y = y_z, m = S$myc, a = az_ox, epi = S$epi, imm = S$imm)
mP    <- stats::lm(y ~ m * a + epi + imm, d_ox)
bP    <- stats::coef(mP)
y_adj <- y_z - bP[["epi"]] * (S$epi - mean(S$epi)) - bP[["imm"]] * (S$imm - mean(S$imm))

coupling_panel <- tibble::tibble(
  sample = as.character(ax$sample), group = as.character(S$group),
  genotype = as.character(S$myc), timepoint = as.character(S$tp),
  x = az_ox, y_unadjusted = y_z, y_adjusted = y_adj)

coupling_lines <- dplyr::bind_rows(lapply(c("unadjusted", "adjusted"), function(fit) {
  dplyr::bind_rows(lapply(c("neg", "pos"), function(g) {
    k <- S$myc == g
    yy <- if (fit == "unadjusted") y_z[k] else y_adj[k]
    cf <- stats::coef(stats::lm(yy ~ az_ox[k]))
    tibble::tibble(fit = fit, genotype = g, intercept = unname(cf[1]), slope = unname(cf[2]))
  }))
}))

out <- list(
  ratios = pr, ratio_line = ratio_line, arm_null = arm_null,
  coupling_interaction = coupling_interaction, coupling_perm = coupling_perm,
  coupling_panel = coupling_panel, coupling_lines = coupling_lines,
  params = list(NSET = NSET, NBIN = NBIN, target_ratio = TARGET))

saveRDS(out, here::here("output", "derived", "two_timeline_verification.rds"))
