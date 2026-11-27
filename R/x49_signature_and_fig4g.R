# Writes e49_signature_and_fig4g.rds: every readout at m3, the raw correlations and the Fig. 1i-style residuals.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "gene_matrix.R"))

PATH_E47  <- file.path(DIR_RESULTS, "e47_mutual_adjustment.rds")
PATH_E48  <- file.path(DIR_RESULTS, "e48_separation_and_fig4g.rds")
PATH_E49  <- file.path(DIR_RESULTS, "e49_signature_and_fig4g.rds")
PATH_SCS  <- file.path(DIR_RESULTS, "scanb_scores.rds")

COHORTS <- c("TCGA", "SCAN-B")
INSTR   <- c(gsva = "level", mitopps = "priority")

EST_ALL  <- c("clean", "M_a", "entangled", "regulon")
EST_4G   <- "clean"
EST_REF  <- "M_a"

SIGS <- list(
  S6 = c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1),
  S5 = c(BBC3 = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1),
  S7 = c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, BMF = -1, MCL1 = -1))
SIG <- names(SIGS)

PRO    <- c("BAD", "BIK", "BBC3", "BID", "BCL2L11", "BMF", "PMAIP1")
ANTI   <- c("BCL2L1", "MCL1", "BCL2", "BCL2L2", "BCL2A1")
TWELVE <- c(PRO, ANTI)
EFF    <- c("BAX", "BAK1", "BOK")

GROUPS <- list(Effectors = c("BAX", "BAK1", "BOK"),
               Activators = c("BID", "BBC3", "BCL2L11"),
               Sensitisers = c("BAD", "PMAIP1", "BMF", "BIK"),
               `Anti-apoptotic` = c("MCL1", "BCL2L2", "BCL2A1", "BCL2",
                                    "BCL2L1"))
FIFTEEN  <- unlist(GROUPS, use.names = FALSE)

RUNG_COV <- list(
  TCGA     = list(m1 = c("PAM50", "purity", "leuko"),
                  m3 = c("PAM50", "purity", "leuko", "PROLIF")),
  `SCAN-B` = list(m1 = "PAM50", m3 = c("PAM50", "PROLIF")))
PAM50_LEVELS <- c("LumA", "LumB", "HER2", "Basal", "Normal")
CI_Q    <- 0.975

.fid     <- function(coh, inst, est, rung, rd)
  paste(coh, inst, est, rung, rd, sep = " | ")

.blom <- function(x) {
  n <- length(x)
  z <- stats::qnorm((rank(x, ties.method = "average") - 0.375) / (n + 0.25))
  as.numeric(scale(z))
}

e47 <- readRDS(PATH_E47)
x48 <- readRDS(PATH_E48)
CM   <- e47$coefficient_matrix
VC   <- e47$vcov
R47  <- e47$results
G3   <- e47$gates$g3

.get_fit <- function(fid) {
  r <- CM[CM$fit_id == fid, ]
  list(fid = fid,
       b  = stats::setNames(unname(r$estimate), r$term),
       se = stats::setNames(unname(r$se), r$term),
       lo = stats::setNames(unname(r$ci_lo), r$term),
       hi = stats::setNames(unname(r$ci_hi), r$term),
       df = unique(r$df), n = unique(r$n), V = VC[[fid]])
}
.contrast <- function(b, V, df) {
  L <- stats::setNames(numeric(length(b)), names(b))
  L[["PROLIF"]] <- 1
  L[["OX"]]     <- -1
  d  <- sum(L * b)
  se <- sqrt(as.numeric(t(L) %*% V[names(b), names(b)] %*% L))
  tq <- stats::qt(CI_Q, df)
  c(diff = d, diff_se = se, diff_lo = d - tq * se, diff_hi = d + tq * se,
    coef_cor = V["PROLIF", "OX"] / sqrt(V["PROLIF", "PROLIF"] * V["OX", "OX"]),
    naive_se = sqrt(V["PROLIF", "PROLIF"] + V["OX", "OX"]))
}
.ext_row <- function(f1, f3, keys, with_diff, void) {
  ct <- .contrast(f3$b, f3$V, f3$df)
  alt_d  <- f3$b[["PROLIF"]] - f3$b[["OX"]]
  alt_se <- sqrt(f3$V["PROLIF", "PROLIF"] + f3$V["OX", "OX"] -
                   2 * f3$V["PROLIF", "OX"])
  na_if <- function(v) if (with_diff) v else NA_real_
  dplyr::bind_cols(keys, tibble::tibble(
    n = f3$n, df_m3 = f3$df, void = void,
    b_OX_m1 = f1$b[["OX"]], ox_lo_m1 = f1$lo[["OX"]], ox_hi_m1 = f1$hi[["OX"]],
    b_MYC_m1 = f1$b[["MYC"]], myc_lo_m1 = f1$lo[["MYC"]],
    myc_hi_m1 = f1$hi[["MYC"]],
    b_OX_m3 = f3$b[["OX"]], ox_lo_m3 = f3$lo[["OX"]], ox_hi_m3 = f3$hi[["OX"]],
    b_MYC_m3 = f3$b[["MYC"]], myc_lo_m3 = f3$lo[["MYC"]],
    myc_hi_m3 = f3$hi[["MYC"]],
    b_PR = f3$b[["PROLIF"]], pr_se = f3$se[["PROLIF"]],
    pr_lo = f3$lo[["PROLIF"]], pr_hi = f3$hi[["PROLIF"]],
    diff = na_if(ct[["diff"]]), diff_se = na_if(ct[["diff_se"]]),
    diff_lo = na_if(ct[["diff_lo"]]), diff_hi = na_if(ct[["diff_hi"]]),
    coef_cor = na_if(ct[["coef_cor"]]), naive_se = na_if(ct[["naive_se"]]),
    alt_dev = if (with_diff) max(abs(ct[["diff"]] - alt_d),
                                 abs(ct[["diff_se"]] - alt_se)) else 0))
}

GRID_S <- tidyr::expand_grid(cohort = COHORTS, instrument = names(INSTR),
                             estimator = EST_ALL, readout = SIG)
EXT_SIG <- vector("list", nrow(GRID_S))
for (i in seq_len(nrow(GRID_S))) {
  g  <- GRID_S[i, ]
  f1 <- .get_fit(.fid(g$cohort, g$instrument, g$estimator, "m1", g$readout))
  f3 <- .get_fit(.fid(g$cohort, g$instrument, g$estimator, "m3", g$readout))
  EXT_SIG[[i]] <- .ext_row(f1, f3, g,
                           with_diff = g$estimator %in% c(EST_4G, EST_REF),
                           void = isTRUE(R47$void[R47$fit_id == f3$fid]))
}
EXT_SIG <- dplyr::bind_rows(EXT_SIG)

G12 <- x48$coefficients %>%
  dplyr::filter(estimator %in% c(EST_4G, EST_REF), readout %in% TWELVE)

mito <- readRDS(PATH_TCGA_MITO)
sc   <- readRDS(PATH_SCS)
sph  <- readRDS(PATH_SCANB_PHENO)
ID <- list(TCGA = colnames(mito$gsva_arms), `SCAN-B` = colnames(sc$gsva_arms))

.log2_genes <- function(path, ids, map, genes) {
  lin <- readRDS(path)
  G  <- log2(lin$mat[, ids, drop = FALSE] + 1)
  rs <- .symbol_resolver(rownames(G), map)
  gr <- .gene_rows(genes, G, rs)
  out <- list(mat = gr$mat[genes, , drop = FALSE])
  out
}
GENES15 <- c(TWELVE, EFF)
GM <- list(TCGA     = .log2_genes(PATH_TCGA_LINEAR, ID$TCGA, NULL, GENES15),
           `SCAN-B` = .log2_genes(PATH_SCANB_LINEAR, ID$`SCAN-B`,
                                  sph$symbol_map, GENES15))

FR47 <- e47$frame

FRAME49 <- dplyr::bind_rows(lapply(COHORTS, function(coh) {
  f <- FR47[FR47$cohort == coh, ]
  for (g in EFF) f[[g]] <- .blom(as.numeric(GM[[coh]]$mat[g, ]))
  f
}))

DSET <- lapply(stats::setNames(COHORTS, COHORTS), function(coh) {
  d <- FRAME49[FRAME49$cohort == coh & FRAME49$in_set, ]
  d$PAM50 <- factor(d$PAM50, levels = PAM50_LEVELS)
  d
})
.fit_e47 <- function(d, readout, inst, est, cov) {
  dd <- data.frame(y = d[[readout]], OX = d[[paste0("OX_", inst)]],
                   MYC = d[[paste0("MYC_", est)]])
  for (cv in cov) dd[[cv]] <- d[[cv]]
  if ("PAM50" %in% cov) dd$PAM50 <- droplevels(dd$PAM50)
  stats::lm(stats::reformulate(c("OX", "MYC", cov), response = "y"), data = dd)
}
.tidy_fit <- function(f, id) {
  s  <- summary(f)$coefficients
  tq <- stats::qt(CI_Q, f$df.residual)
  tibble::tibble(fit_id = id, term = rownames(s), estimate = s[, 1],
                 se = s[, 2], t = s[, 3], p = s[, 4],
                 ci_lo = s[, 1] - tq * s[, 2], ci_hi = s[, 1] + tq * s[, 2],
                 n = stats::nobs(f), df = f$df.residual)
}
.as_fit <- function(f, fid) {
  td <- .tidy_fit(f, fid)
  list(fid = fid,
       b  = stats::setNames(td$estimate, td$term),
       se = stats::setNames(td$se, td$term),
       lo = stats::setNames(td$ci_lo, td$term),
       hi = stats::setNames(td$ci_hi, td$term),
       df = f$df.residual, n = stats::nobs(f), V = stats::vcov(f))
}

VOID_M3 <- G3 %>% dplyr::distinct(cohort, estimator, void_m3)
GRID_E <- tidyr::expand_grid(cohort = COHORTS, instrument = names(INSTR),
                             estimator = EST_ALL, readout = EFF)
EXT_EFF <- vector("list", nrow(GRID_E))
for (i in seq_len(nrow(GRID_E))) {
  g  <- GRID_E[i, ]
  fl <- list()
  for (rung in c("m1", "m3")) {
    fid <- .fid(g$cohort, g$instrument, g$estimator, rung, g$readout)
    f <- .fit_e47(DSET[[g$cohort]], g$readout, g$instrument, g$estimator,
                  RUNG_COV[[g$cohort]][[rung]])
    fl[[rung]] <- .as_fit(f, fid)
  }
  vd <- VOID_M3$void_m3[VOID_M3$cohort == g$cohort &
                          VOID_M3$estimator == g$estimator]
  EXT_EFF[[i]] <- .ext_row(fl$m1, fl$m3, g, with_diff = TRUE, void = vd)
}
EXT_EFF <- dplyr::bind_rows(EXT_EFF)

ALLX <- dplyr::bind_rows(
  EXT_SIG %>% dplyr::mutate(source = "E47, re-read"),
  G12 %>% dplyr::select(dplyr::any_of(names(EXT_SIG))) %>%
    dplyr::mutate(source = "E48, re-read"),
  EXT_EFF %>% dplyr::mutate(source = "E49, effector fit"))

EXPO <- c(OX_gsva = "OXPHOS level", OX_mitopps = "OXPHOS priority",
          MYC_clean = "MYC_UP.V1_UP", MYC_M_a = "Felsher, reference",
          MYC_entangled = "Hallmark MYC targets", MYC_regulon = "CollecTRI regulon",
          PROLIF = "Proliferation")
RAWC <- dplyr::bind_rows(lapply(COHORTS, function(coh) {
  d <- DSET[[coh]]
  tidyr::expand_grid(readout = c(SIG, FIFTEEN), exposure = names(EXPO)) %>%
    dplyr::mutate(cohort = coh, .before = 1) %>%
    dplyr::mutate(rho = mapply(function(r, e)
      stats::cor(d[[r]], d[[e]], method = "spearman"), readout, exposure))
}))

FIG1I <- list(); FIG1I_RES <- list(); FIG1I_DEC <- list()
C3M3P <- x48$c3 %>% dplyr::filter(rung == "m3", instrument == "mitopps")
for (coh in COHORTS) {
  d   <- DSET[[coh]]
  cov <- RUNG_COV[[coh]][["m3"]]
  dd  <- data.frame(MYC = d$MYC_M_a)
  for (cv in cov) dd[[cv]] <- d[[cv]]
  dd$PAM50 <- droplevels(dd$PAM50)
  Xc <- stats::model.matrix(stats::reformulate(c("MYC", cov)), data = dd)
  y  <- d$BBC3 - d$BCL2L1
  yr <- stats::lm.fit(Xc, y)$residuals
  xr <- stats::lm.fit(Xc, d$OX_mitopps)$residuals
  slope <- sum(xr * yr) / sum(xr^2)
  b_bbc3   <- .get_fit(.fid(coh, "mitopps", EST_REF, "m3", "BBC3"))$b[["OX"]]
  b_bcl2l1 <- .get_fit(.fid(coh, "mitopps", EST_REF, "m3", "BCL2L1"))$b[["OX"]]
  c3 <- C3M3P[C3M3P$cohort == coh, ]
  br  <- stats::quantile(xr, probs = seq(0, 1, 0.1), names = FALSE, type = 7)
  dec <- cut(xr, breaks = br, include.lowest = TRUE, labels = FALSE)
  FIG1I_RES[[coh]] <- tibble::tibble(sample_id = d$sample_id, cohort = coh,
                                     x_resid = xr, y_resid = yr, decile = dec)
  FIG1I_DEC[[coh]] <- FIG1I_RES[[coh]] %>%
    dplyr::group_by(cohort, decile) %>%
    dplyr::summarise(n = dplyr::n(), x = mean(x_resid), y = mean(y_resid),
                     .groups = "drop")
  FIG1I[[coh]] <- tibble::tibble(
    cohort = coh, n = nrow(d), slope = slope,
    slope_lo = -c3$ci_hi, slope_hi = -c3$ci_lo,
    partial_r = stats::cor(xr, yr),
    b_OX_BBC3 = b_bbc3, b_OX_BCL2L1 = b_bcl2l1,
    interval_source = "E48 C3: 2,000 paired bootstrap resamples, negated")
}
FIG1I     <- dplyr::bind_rows(FIG1I)
FIG1I_RES <- dplyr::bind_rows(FIG1I_RES)
FIG1I_DEC <- dplyr::bind_rows(FIG1I_DEC)

saveRDS(list(
  all_readouts_m3        = ALLX,
  raw_correlations       = RAWC,
  fig1i                  = list(summary = FIG1I, deciles = FIG1I_DEC,
                                residuals = FIG1I_RES)), PATH_E49)
