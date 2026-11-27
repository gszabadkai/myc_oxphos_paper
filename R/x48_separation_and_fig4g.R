# Writes e48_separation_and_fig4g.rds: the coefficient table, the C3 contrast and the ED Fig. 6a and 6b displays.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E47 <- file.path(DIR_RESULTS, "e47_mutual_adjustment.rds")
PATH_E39 <- file.path(DIR_RESULTS, "e39_prepare_and_gate.rds")
PATH_E48  <- file.path(DIR_RESULTS, "e48_separation_and_fig4g.rds")

COHORTS <- c("TCGA", "SCAN-B")
INSTR   <- c(gsva = "level", mitopps = "priority")
BLOCK_ORDER <- c("TCGA gsva", "TCGA mitopps", "SCAN-B gsva", "SCAN-B mitopps")

EST_READ  <- "M_a"
EST_AGREE <- "clean"
EST_NAME  <- c(clean = "MYC_UP.V1_UP (1.5%)",
               M_a = "Felsher, reference (14.8%)",
               entangled = "Hallmark MYC targets (23.5%)",
               regulon = "CollecTRI MYC regulon")

READ3  <- c("BBC3", "BCL2L1", "MCL1")
PRO    <- c("BAD", "BIK", "BBC3", "BID", "BCL2L11", "BMF", "PMAIP1")
ANTI   <- c("BCL2L1", "MCL1", "BCL2", "BCL2L2", "BCL2A1")
TWELVE <- c(PRO, ANTI)

RUNG_COV <- list(
  TCGA     = list(m1 = c("PAM50", "purity", "leuko"),
                  m3 = c("PAM50", "purity", "leuko", "PROLIF")),
  `SCAN-B` = list(m1 = "PAM50", m3 = c("PAM50", "PROLIF")))
PAM50_LEVELS <- c("LumA", "LumB", "HER2", "Basal", "Normal")

BAND_SEP <- 0.60
BAND_ID  <- 0.80
CI_Q     <- 0.975
BOOT_N   <- 2000L

.band    <- function(r) ifelse(abs(r) >= BAND_ID, "0.80 or above",
                         ifelse(abs(r) >= BAND_SEP, "0.60 to 0.80",
                                "below 0.60"))
.fid     <- function(coh, inst, est, rung, rd)
  paste(coh, inst, est, rung, rd, sep = " | ")

e47 <- readRDS(PATH_E47)
e39 <- readRDS(PATH_E39)

CM  <- e47$coefficient_matrix
VC  <- e47$vcov
R47 <- e47$results

GRID_A <- dplyr::bind_rows(
  tidyr::expand_grid(cohort = COHORTS, instrument = names(INSTR),
                     estimator = c(EST_READ, EST_AGREE), readout = TWELVE),
  tidyr::expand_grid(cohort = COHORTS, instrument = names(INSTR),
                     estimator = c("regulon", "entangled"), readout = READ3))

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

EXT <- vector("list", nrow(GRID_A))
for (i in seq_len(nrow(GRID_A))) {
  g  <- GRID_A[i, ]
  f1 <- .get_fit(.fid(g$cohort, g$instrument, g$estimator, "m1", g$readout))
  f3 <- .get_fit(.fid(g$cohort, g$instrument, g$estimator, "m3", g$readout))
  ct <- .contrast(f3$b, f3$V, f3$df)
  alt_d  <- f3$b[["PROLIF"]] - f3$b[["OX"]]
  alt_se <- sqrt(f3$V["PROLIF", "PROLIF"] + f3$V["OX", "OX"] -
                   2 * f3$V["PROLIF", "OX"])
  EXT[[i]] <- tibble::tibble(
    cohort = g$cohort, instrument = g$instrument, estimator = g$estimator,
    readout = g$readout, n = f3$n, df_m3 = f3$df,
    void = isTRUE(R47$void[R47$fit_id == f3$fid]),
    b_OX_m1 = f1$b[["OX"]], ox_lo_m1 = f1$lo[["OX"]], ox_hi_m1 = f1$hi[["OX"]],
    b_MYC_m1 = f1$b[["MYC"]], myc_lo_m1 = f1$lo[["MYC"]],
    myc_hi_m1 = f1$hi[["MYC"]],
    b_OX_m3 = f3$b[["OX"]], ox_lo_m3 = f3$lo[["OX"]], ox_hi_m3 = f3$hi[["OX"]],
    b_MYC_m3 = f3$b[["MYC"]], myc_lo_m3 = f3$lo[["MYC"]],
    myc_hi_m3 = f3$hi[["MYC"]],
    b_PR = f3$b[["PROLIF"]], pr_se = f3$se[["PROLIF"]],
    pr_lo = f3$lo[["PROLIF"]], pr_hi = f3$hi[["PROLIF"]],
    diff = ct[["diff"]], diff_se = ct[["diff_se"]], diff_lo = ct[["diff_lo"]],
    diff_hi = ct[["diff_hi"]], coef_cor = ct[["coef_cor"]],
    naive_se = ct[["naive_se"]],
    alt_dev = max(abs(ct[["diff"]] - alt_d), abs(ct[["diff_se"]] - alt_se)))
}
EXT <- dplyr::bind_rows(EXT)

FRM <- e47$frame %>%
  dplyr::mutate(PAM50 = factor(PAM50, levels = PAM50_LEVELS))
DSET <- lapply(stats::setNames(COHORTS, COHORTS), function(coh) {
  d <- FRM[FRM$cohort == coh & FRM$in_set, ]
  d$PAM50 <- droplevels(d$PAM50)
  d
})
.design <- function(d, inst, est, cov) {
  dd <- data.frame(OX = d[[paste0("OX_", inst)]], MYC = d[[paste0("MYC_", est)]])
  for (cv in cov) dd[[cv]] <- d[[cv]]
  for (fc in intersect(cov, c("PAM50", "TP53_status"))) {
    dd[[fc]] <- droplevels(dd[[fc]])
  }
  stats::model.matrix(stats::reformulate(c("OX", "MYC", cov)), data = dd)
}
E39G <- e39$gate %>%
  dplyr::filter(pair == "MYC vs PROLIF_DISJOINT") %>%
  dplyr::select(cohort, n, rho) %>%
  dplyr::mutate(band = .band(rho))

SEC9 <- list()
k <- 0L
for (coh in COHORTS) for (inst in names(INSTR)) {
  k <- k + 1L
  d <- DSET[[coh]]
  for (rung in c("m3")) {
    X  <- .design(d, inst, EST_READ, RUNG_COV[[coh]][[rung]])
    y1 <- d$BCL2L1
    y2 <- d$BBC3
    b1 <- stats::lm.fit(X, y1)$coefficients[["OX"]]
    b2 <- stats::lm.fit(X, y2)$coefficients[["OX"]]
    s1 <- .get_fit(.fid(coh, inst, EST_READ, rung, "BCL2L1"))
    s2 <- .get_fit(.fid(coh, inst, EST_READ, rung, "BBC3"))
    set.seed(PROJECT_SEED + k)
    n <- nrow(X)
    reps <- numeric(BOOT_N)
    for (b in seq_len(BOOT_N)) {
      idx <- sample.int(n, n, replace = TRUE)
      Xb  <- X[idx, , drop = FALSE]
      reps[b] <- stats::lm.fit(Xb, y1[idx])$coefficients[["OX"]] -
                 stats::lm.fit(Xb, y2[idx])$coefficients[["OX"]]
    }
    ci <- stats::quantile(reps, c(0.025, 0.975), names = FALSE, type = 7)
    SEC9[[length(SEC9) + 1L]] <- tibble::tibble(
      cohort = coh, instrument = inst, rung = rung, n = n,
      b_OX_BCL2L1 = s1$b[["OX"]], lo_BCL2L1 = s1$lo[["OX"]],
      hi_BCL2L1 = s1$hi[["OX"]],
      b_OX_BBC3 = s2$b[["OX"]], lo_BBC3 = s2$lo[["OX"]], hi_BBC3 = s2$hi[["OX"]],
      delta = b1 - b2, ci_lo = ci[1], ci_hi = ci[2])
  }
}
C3 <- dplyr::bind_rows(SEC9)

VARS <- c(OX_gsva = "OXPHOS level", OX_mitopps = "OXPHOS priority",
          MYC_clean = unname(EST_NAME[["clean"]]),
          MYC_M_a = unname(EST_NAME[["M_a"]]),
          MYC_entangled = unname(EST_NAME[["entangled"]]),
          MYC_regulon = unname(EST_NAME[["regulon"]]),
          PROLIF = "Proliferation")
CORR <- dplyr::bind_rows(lapply(COHORTS, function(coh) {
  m <- stats::cor(as.matrix(DSET[[coh]][, names(VARS)]), method = "spearman")
  ij <- which(lower.tri(m), arr.ind = TRUE)
  tibble::tibble(cohort = coh, var_row = rownames(m)[ij[, 1]],
                 var_col = colnames(m)[ij[, 2]], rho = m[ij])
})) %>% dplyr::mutate(band = .band(rho))

BANDS <- c("below 0.60", "0.60 to 0.80", "0.80 or above")
TILE <- CORR %>%
  dplyr::mutate(x = factor(unname(VARS[var_col]), levels = unname(VARS)),
                y = factor(unname(VARS[var_row]), levels = rev(unname(VARS))),
                label = sprintf("%.2f", rho),
                band = factor(band, levels = BANDS))
TILE39 <- E39G %>%
  dplyr::mutate(x = factor("Reference MYC score\nvs proliferation"),
                y = factor(cohort, levels = rev(c("GSE25066", "GSE194040",
                                                  "GSE164458"))),
                label = sprintf("%.2f", rho), band = factor(band, levels = BANDS))

DC <- e47$displays$C_coefficients
DD <- e47$displays$C_difference
EDB_ROWS <- tibble::tibble(block = BLOCK_ORDER, y_row = -1.2 * (1:4))
OFF_EDB  <- c(bcl2l1_without = 0.30, bcl2l1_with = 0.12, bbc3_without = -0.12,
              bbc3_with = -0.30)
OFF_EDBD <- c(diff_without = 0.12, diff_with = -0.12)
C3M3 <- C3 %>% dplyr::filter(rung == "m3")
PF_EDB <- dplyr::bind_rows(
  DC %>% dplyr::transmute(block = paste(cohort, instrument),
                          key = ifelse(gene == "BCL2L1", "bcl2l1_without",
                                       "bbc3_without"),
                          est, lo, hi, source = "E47 Display C"),
  C3M3 %>% dplyr::transmute(block = paste(cohort, instrument),
                            key = "bcl2l1_with", est = b_OX_BCL2L1,
                            lo = lo_BCL2L1, hi = hi_BCL2L1,
                            source = "E47 m3 fit"),
  C3M3 %>% dplyr::transmute(block = paste(cohort, instrument),
                            key = "bbc3_with", est = b_OX_BBC3, lo = lo_BBC3,
                            hi = hi_BBC3, source = "E47 m3 fit")) %>%
  dplyr::left_join(EDB_ROWS, by = "block") %>%
  dplyr::mutate(y_mark = y_row + unname(OFF_EDB[key]), void = FALSE,
                key = factor(key, levels = names(OFF_EDB)))
PF_EDBD <- dplyr::bind_rows(
  DD %>% dplyr::transmute(block = paste(cohort, instrument),
                          key = "diff_without", est, lo, hi,
                          source = "E47 Display C"),
  C3M3 %>% dplyr::transmute(block = paste(cohort, instrument),
                            key = "diff_with", est = delta, lo = ci_lo,
                            hi = ci_hi, source = "C3")) %>%
  dplyr::left_join(EDB_ROWS, by = "block") %>%
  dplyr::mutate(y_mark = y_row + unname(OFF_EDBD[key]), void = FALSE,
                key = factor(key, levels = names(OFF_EDBD)))

saveRDS(list(
  coefficients      = EXT,
  c3                = C3,
  displays          = list(ed_a = TILE, ed_a_e39 = TILE39,
                           ed_b_coefficients = PF_EDB,
                           ed_b_difference = PF_EDBD)), PATH_E48)
