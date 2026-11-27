# Writes e47_mutual_adjustment.rds: MYC and OXPHOS coefficients on the BCL-2-family readouts, each adjusted for the other.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "gene_matrix.R"))

PATH_E34  <- file.path(DIR_RESULTS, "e34_quadrant_configuration.rds")
PATH_NEW  <- file.path(DIR_RESULTS, "new_set_scores.rds")
PATH_SCS  <- file.path(DIR_RESULTS, "scanb_scores.rds")
PATH_E47  <- file.path(DIR_RESULTS, "e47_mutual_adjustment.rds")

COHORTS <- c("TCGA", "SCAN-B")
INSTR   <- c(gsva = "GSVA", mitopps = "mitoPPS")
OX_ARM  <- "OXPHOS subunits"
PROLIF_SET <- "PROLIF_DISJOINT"

EST <- c(clean     = "MYC_UP.V1_UP__MITOSTRIP",
         M_a       = "FELSHER__MITOSTRIP",
         entangled = "HALLMARK_MYC_TARGETS_V1__MITOSTRIP",
         regulon   = "M_b__MITOSTRIP")
EST_PRIMARY  <- "M_a"

PRO    <- c("BAD", "BIK", "BBC3", "BID", "BCL2L11", "BMF", "PMAIP1")
ANTI   <- c("BCL2L1", "MCL1", "BCL2", "BCL2L2", "BCL2A1")
TWELVE <- c(PRO, ANTI)

SIGS <- list(
  S6 = c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1),
  S5 = c(BBC3 = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1),
  S7 = c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, BMF = -1, MCL1 = -1))
ARMS <- list(arm_trigger  = c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1),
             arm_guardian = c(BCL2L1 = 1, MCL1 = -1))
READOUTS <- c(names(SIGS), names(ARMS), TWELVE)

RUNG_COV <- list(
  TCGA     = list(m1 = c("PAM50", "purity", "leuko"),
                  m3 = c("PAM50", "purity", "leuko", "PROLIF")),
  `SCAN-B` = list(m1 = "PAM50", m3 = c("PAM50", "PROLIF")))
RUNGS      <- c("m1", "m3")

SET_COLS <- list(TCGA     = c("quad_gsva", "quad_mitopps", "PAM50", "purity",
                              "leuko"),
                 `SCAN-B` = c("quad_gsva", "quad_mitopps", "PAM50"))

BAND_SEP <- 0.60
BAND_ID  <- 0.80
BOOT_N   <- 2000L
CI_Q     <- 0.975

.blom <- function(x) {
  n <- length(x)
  z <- stats::qnorm((rank(x, ties.method = "average") - 0.375) / (n + 0.25))
  as.numeric(scale(z))
}

e34  <- readRDS(PATH_E34)
FR   <- e34$analysis_frames
mito <- readRDS(PATH_TCGA_MITO)
nw   <- readRDS(PATH_NEW)
sc   <- readRDS(PATH_SCS)
sph  <- readRDS(PATH_SCANB_PHENO)

ID <- list(TCGA = colnames(mito$gsva_arms), `SCAN-B` = colnames(sc$gsva_arms))

.log2_twelve <- function(path, ids, map) {
  lin <- readRDS(path)
  G  <- log2(lin$mat[, ids, drop = FALSE] + 1)
  gr <- .gene_rows(TWELVE, G, .symbol_resolver(rownames(G), map))
  gr$mat[TWELVE, , drop = FALSE]
}
GM <- list(TCGA     = .log2_twelve(PATH_TCGA_LINEAR, ID$TCGA, NULL),
           `SCAN-B` = .log2_twelve(PATH_SCANB_LINEAR, ID$`SCAN-B`,
                                   sph$symbol_map))

.score <- function(M, signs) {
  X  <- M[names(signs), , drop = FALSE]
  Z <- t(scale(t(X)))
  .blom(as.numeric(colMeans(sweep(Z, 1L, signs, "*"))))
}
BUILT <- lapply(COHORTS, function(coh) {
  M <- GM[[coh]]
  out <- c(lapply(SIGS, function(s) .score(M, s)),
           lapply(ARMS, function(s) .score(M, s)),
           lapply(stats::setNames(TWELVE, TWELVE),
                  function(g) .blom(as.numeric(M[g, ]))))
  out
})
names(BUILT) <- COHORTS

.row <- function(M, r, ids) {
  v <- as.numeric(M[r, ids])
  v
}
RAW <- list(
  TCGA = list(
    OX_gsva    = .row(mito$gsva_arms,    OX_ARM, ID$TCGA),
    OX_mitopps = .row(mito$mitopps_arms, OX_ARM, ID$TCGA),
    MYC_clean     = .row(nw$tcga_gsva_new, EST[["clean"]], ID$TCGA),
    MYC_M_a       = .row(nw$tcga_gsva_new, EST[["M_a"]], ID$TCGA),
    MYC_entangled = .row(nw$tcga_gsva_new, EST[["entangled"]], ID$TCGA),
    MYC_regulon   = .row(nw$tcga_M_b_variants, EST[["regulon"]], ID$TCGA),
    PROLIF     = .row(mito$gsva_cov, PROLIF_SET, ID$TCGA)),
  `SCAN-B` = list(
    OX_gsva    = .row(sc$gsva_arms,    OX_ARM, ID$`SCAN-B`),
    OX_mitopps = .row(sc$mitopps_arms, OX_ARM, ID$`SCAN-B`),
    MYC_clean     = .row(sc$gsva_new, EST[["clean"]], ID$`SCAN-B`),
    MYC_M_a       = .row(sc$gsva_new, EST[["M_a"]], ID$`SCAN-B`),
    MYC_entangled = .row(sc$gsva_new, EST[["entangled"]], ID$`SCAN-B`),
    MYC_regulon   = .row(sc$M_b_variants, EST[["regulon"]], ID$`SCAN-B`),
    PROLIF     = .row(sc$gsva_cov, PROLIF_SET, ID$`SCAN-B`)))

.frame <- function(coh) {
  f <- FR[[coh]]
  r <- RAW[[coh]]
  d <- tibble::tibble(
    sample_id = f$sample_id, cohort = coh,
    in_set = stats::complete.cases(f[, SET_COLS[[coh]]]),
    quad_gsva = f$quad_gsva, quad_mitopps = f$quad_mitopps,
    PAM50 = f$PAM50, purity = f$purity, leuko = f$leuko, PROLIF = f$PROLIF)
  for (nm in setdiff(names(r), "PROLIF")) {
    d[[paste0(nm, "_raw")]] <- r[[nm]]
    d[[nm]] <- .blom(r[[nm]])
  }
  d$S6 <- f$config_comp
  d$S5 <- BUILT[[coh]]$S5
  d$S7 <- BUILT[[coh]]$S7
  d$arm_trigger  <- f$arm_trigger
  d$arm_guardian <- f$arm_guardian
  for (g in TWELVE) d[[g]] <- f[[paste0("g_", g)]]
  d
}
DF <- lapply(stats::setNames(COHORTS, COHORTS), .frame)

.band <- function(r) ifelse(abs(r) >= BAND_ID, "NOT IDENTIFIABLE",
                     ifelse(abs(r) >= BAND_SEP, "not cleanly separable", "fine"))
G3 <- dplyr::bind_rows(lapply(COHORTS, function(coh) {
  d <- DF[[coh]][DF[[coh]]$in_set, ]
  dplyr::bind_rows(lapply(names(INSTR), function(inst) {
    dplyr::bind_rows(lapply(names(EST), function(e) {
      o <- d[[paste0("OX_", inst)]]
      m <- d[[paste0("MYC_", e)]]
      tibble::tibble(cohort = coh, instrument = inst, estimator = e,
                     rho_OX_MYC = stats::cor(o, m, method = "spearman"),
                     rho_MYC_PROLIF = stats::cor(m, d$PROLIF, method = "spearman"),
                     rho_OX_PROLIF = stats::cor(o, d$PROLIF, method = "spearman"))
    }))
  }))
})) %>%
  dplyr::mutate(band_OX_MYC = .band(rho_OX_MYC),
                band_MYC_PROLIF = .band(rho_MYC_PROLIF),
                band_OX_PROLIF = .band(rho_OX_PROLIF),
                void_m3 = abs(rho_MYC_PROLIF) >= BAND_ID)
VOID <- G3 %>% dplyr::distinct(cohort, estimator, void_m3)

GRID <- tidyr::expand_grid(cohort = COHORTS, instrument = names(INSTR),
                           estimator = names(EST), rung = RUNGS,
                           readout = READOUTS)
GRID$fit_id <- paste(GRID$cohort, GRID$instrument, GRID$estimator, GRID$rung,
                     GRID$readout, sep = " | ")

.fit_one <- function(coh, inst, est, rung, readout) {
  d   <- DF[[coh]][DF[[coh]]$in_set, ]
  cov <- RUNG_COV[[coh]][[rung]]
  dd  <- data.frame(y = d[[readout]], OX = d[[paste0("OX_", inst)]],
                    MYC = d[[paste0("MYC_", est)]])
  for (cv in cov) dd[[cv]] <- d[[cv]]
  if ("PAM50" %in% cov) dd$PAM50 <- droplevels(dd$PAM50)
  stats::lm(stats::reformulate(c("OX", "MYC", cov), response = "y"), data = dd)
}

COEF <- vector("list", nrow(GRID))
VCOV <- vector("list", nrow(GRID))
names(VCOV) <- GRID$fit_id
for (i in seq_len(nrow(GRID))) {
  g <- GRID[i, ]
  f <- .fit_one(g$cohort, g$instrument, g$estimator, g$rung, g$readout)
  s <- summary(f)$coefficients
  tq <- stats::qt(CI_Q, f$df.residual)
  COEF[[i]] <- tibble::tibble(
    fit_id = g$fit_id, cohort = g$cohort, instrument = g$instrument,
    estimator = g$estimator, rung = g$rung, readout = g$readout,
    term = rownames(s), estimate = s[, 1], se = s[, 2],
    ci_lo = s[, 1] - tq * s[, 2], ci_hi = s[, 1] + tq * s[, 2],
    n = stats::nobs(f), df = f$df.residual)
  VCOV[[i]] <- stats::vcov(f)
}
COEF <- dplyr::bind_rows(COEF)

RES <- COEF %>%
  dplyr::filter(term %in% c("OX", "MYC")) %>%
  dplyr::select(fit_id, cohort, instrument, estimator, rung, readout, term,
                estimate, ci_lo, ci_hi) %>%
  tidyr::pivot_wider(names_from = term,
                     values_from = c(estimate, ci_lo, ci_hi)) %>%
  dplyr::rename(b_OX = estimate_OX, ox_lo = ci_lo_OX, ox_hi = ci_hi_OX,
                b_MYC = estimate_MYC, myc_lo = ci_lo_MYC,
                myc_hi = ci_hi_MYC) %>%
  dplyr::left_join(VOID, by = c("cohort", "estimator")) %>%
  dplyr::mutate(void = rung == "m3" & void_m3) %>%
  dplyr::select(-void_m3)

SEC9 <- list()
k <- 0L
for (coh in COHORTS) for (inst in names(INSTR)) {
  k <- k + 1L
  d   <- DF[[coh]][DF[[coh]]$in_set, ]
  cov <- RUNG_COV[[coh]][["m1"]]
  dd  <- data.frame(OX = d[[paste0("OX_", inst)]], MYC = d$MYC_M_a)
  for (cv in cov) dd[[cv]] <- d[[cv]]
  if ("PAM50" %in% cov) dd$PAM50 <- droplevels(dd$PAM50)
  X  <- stats::model.matrix(stats::reformulate(c("OX", "MYC", cov)), data = dd)
  y1 <- d$BCL2L1
  y2 <- d$BBC3
  b1 <- stats::lm.fit(X, y1)$coefficients[["OX"]]
  b2 <- stats::lm.fit(X, y2)$coefficients[["OX"]]
  r1 <- RES %>% dplyr::filter(readout == "BCL2L1", estimator == EST_PRIMARY,
                              rung == "m1", cohort == coh, instrument == inst)
  r2 <- RES %>% dplyr::filter(readout == "BBC3", estimator == EST_PRIMARY,
                              rung == "m1", cohort == coh, instrument == inst)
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
  SEC9[[k]] <- tibble::tibble(
    cohort = coh, instrument = inst,
    b_OX_BCL2L1 = r1$b_OX, lo_BCL2L1 = r1$ox_lo, hi_BCL2L1 = r1$ox_hi,
    b_OX_BBC3 = r2$b_OX, lo_BBC3 = r2$ox_lo, hi_BBC3 = r2$ox_hi,
    delta = b1 - b2, ci_lo = ci[1], ci_hi = ci[2])
}
SEC9 <- dplyr::bind_rows(SEC9)

C_Y <- c("TCGA gsva" = 4, "TCGA mitopps" = 3, "SCAN-B gsva" = 2,
         "SCAN-B mitopps" = 1)
PC1 <- dplyr::bind_rows(
  SEC9 %>% dplyr::transmute(cohort, instrument, gene = "BCL2L1",
                            est = b_OX_BCL2L1, lo = lo_BCL2L1, hi = hi_BCL2L1),
  SEC9 %>% dplyr::transmute(cohort, instrument, gene = "BBC3",
                            est = b_OX_BBC3, lo = lo_BBC3, hi = hi_BBC3)) %>%
  dplyr::mutate(y_mark = unname(C_Y[paste(cohort, instrument)]) +
                  ifelse(gene == "BCL2L1", 0.12, -0.12),
                gene = factor(gene, levels = c("BCL2L1", "BBC3")))
PC2 <- SEC9 %>% dplyr::transmute(cohort, instrument, est = delta, lo = ci_lo,
                                 hi = ci_hi,
                                 y_mark = unname(C_Y[paste(cohort, instrument)]))

FRAME <- dplyr::bind_rows(DF) %>% dplyr::mutate(PAM50 = as.character(PAM50))

saveRDS(list(
  results          = RES,
  coefficient_matrix = COEF,
  vcov             = VCOV,
  frame            = FRAME,
  gates            = list(g3 = G3),
  displays         = list(C_coefficients = PC1,
                          C_difference = PC2)), PATH_E47)
