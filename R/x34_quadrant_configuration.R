# Writes e34_quadrant_configuration.rds: BCL-2 family group means by MYC x OXPHOS quadrant and the analysis frames.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "gene_matrix.R"))

PATH_E34         <- file.path(DIR_RESULTS, "e34_quadrant_configuration.rds")

PATH_STATE <- here::here("output", "derived", "state_definition.rds")

ARM_OX      <- "OXPHOS subunits"
PROLIF_COV  <- "PROLIF_DISJOINT"

TRIGGER  <- c("BBC3", "BID", "BIK", "BAD")
GUARDIAN <- c("BCL2L1", "MCL1")
CONFIG_SIGN <- c(BBC3 = 1, BID = 1, BIK = 1, BAD = 1, BCL2L1 = 1, MCL1 = -1)
PRIMING_PRO  <- c("BCL2L11", "BMF", "PMAIP1", "BBC3", "BID", "BAD", "BIK")
PRIMING_ANTI <- c("BCL2", "BCL2L1", "MCL1", "BCL2L2", "BCL2A1")
TWELVE <- c(PRIMING_PRO, PRIMING_ANTI)

READ_PRIMARY <- c(config_comp = "configuration composite")
READ_ARMS    <- c(arm_trigger = "trigger arm", arm_guardian = "guardian arm")
READ_GENES   <- stats::setNames(TWELVE, paste0("g_", TWELVE))
READOUTS     <- c(READ_PRIMARY, READ_ARMS, READ_GENES)

QLEV <- c("Q1 MYC-low OXPHOS-low", "Q2 MYC-low OXPHOS-high",
          "Q3 MYC-high OXPHOS-low", "Q4 MYC-high OXPHOS-high")
INSTR        <- c(gsva = "OX_gsva", mitopps = "OX_mitopps")
PAM50_LEVELS <- c("LumA", "LumB", "HER2", "Basal", "Normal")

st <- readRDS(PATH_STATE)
.build_state <- st$build_state
LV <- st$spec$levels

frames <- readRDS(file.path(DIR_RESULTS, "frames.rds"))$frames
mito   <- readRDS(PATH_TCGA_MITO)
sc     <- readRDS(file.path(DIR_RESULTS, "scanb_scores.rds"))
sph    <- readRDS(PATH_SCANB_PHENO)
ID_T   <- colnames(mito$gsva_arms)
ID_S   <- colnames(sc$gsva_arms)

.log2_genes <- function(path, ids, map) {
  lin <- readRDS(path)
  G  <- log2(lin$mat[, ids, drop = FALSE] + 1)
  gr <- .gene_rows(TWELVE, G, .symbol_resolver(rownames(G), map))
  list(mat = gr$mat[TWELVE, , drop = FALSE])
}
gt <- .log2_genes(PATH_TCGA_LINEAR, ID_T, NULL)
gs <- .log2_genes(PATH_SCANB_LINEAR, ID_S, sph$symbol_map)

.composites <- function(GM) {
  M  <- GM[names(CONFIG_SIGN), , drop = FALSE]
  ZG <- t(scale(t(M)))
  .signed_mean <- function(genes) as.numeric(
    colMeans(sweep(ZG[genes, , drop = FALSE], 1L, CONFIG_SIGN[genes], "*")))
  out <- list(config_comp  = .signed_mean(names(CONFIG_SIGN)),
              arm_trigger  = .signed_mean(TRIGGER),
              arm_guardian = .signed_mean(GUARDIAN))
  for (g in TWELVE) out[[paste0("g_", g)]] <- as.numeric(GM[g, ])
  out
}
RAW <- list(TCGA = .composites(gt$mat), `SCAN-B` = .composites(gs$mat))

.frame_for <- function(coh, ids) {
  f <- frames[frames$cohort == coh, ]
  f <- f[match(ids, f$sample_id), ]
  f
}
FT <- .frame_for("TCGA", ID_T)
FS <- .frame_for("SCAN-B", ID_S)

.build_quadrant <- function(S, buffer) {
  states <- list()
  for (inst in names(INSTR)) {
    rebuilt <- .build_state(S$MYC, S[[INSTR[[inst]]]], buffer)
    states[[inst]] <- rebuilt
  }
  myc_high <- states$gsva != LV[1]
  Q <- tibble::tibble(sample_id = S$sample_id, myc_high = myc_high)
  for (inst in names(INSTR)) {
    ox           <- S[[INSTR[[inst]]]]
    probe <- .build_state(ifelse(is.na(S$MYC), NA_real_, ox), ox, buffer)
    ox_high <- probe != LV[1]
    q <- dplyr::case_when(
      !myc_high & !ox_high ~ QLEV[1],
      !myc_high &  ox_high ~ QLEV[2],
       myc_high & !ox_high ~ QLEV[3],
       myc_high &  ox_high ~ QLEV[4])
    Q[[paste0("quad_", inst)]] <- factor(q, levels = QLEV)
  }
  list(Q = Q)
}

ST <- st$tcga$state
ST$sample_id <- ST$patient
QT <- .build_quadrant(ST, ST$BUFFER_gistic)

SS <- tibble::tibble(
  sample_id  = ID_S,
  MYC        = as.numeric(sc$gsva_new[MYC_REF, ID_S]),
  OX_gsva    = as.numeric(sc$gsva_arms[ARM_OX, ID_S]),
  OX_mitopps = as.numeric(sc$mitopps_arms[ARM_OX, ID_S]))
QS <- .build_quadrant(SS, rep(FALSE, nrow(SS)))

.blom <- function(x) {
  n <- length(x)
  z <- stats::qnorm((rank(x, ties.method = "average") - 0.375) / (n + 0.25))
  as.numeric(scale(z))
}
.blom_na <- function(x) {
  out <- rep(NA_real_, length(x))
  ok  <- !is.na(x)
  if (any(ok)) out[ok] <- .blom(x[ok])
  out
}

.frame <- function(ids, Q, FR, raw, prolif) {
  qi <- match(ids, Q$sample_id)
  dat <- tibble::tibble(
    sample_id    = ids,
    quad_gsva    = Q$quad_gsva[qi],
    quad_mitopps = Q$quad_mitopps[qi],
    PAM50        = factor(as.character(FR$PAM50), levels = PAM50_LEVELS),
    purity       = .blom_na(FR$purity),
    leuko        = .blom_na(FR$leuko),
    PROLIF       = .blom(prolif))
  for (r in names(READOUTS)) {
    dat[[r]] <- .blom(raw[[r]])
  }
  dat
}
DAT <- list(
  TCGA = .frame(ID_T, QT$Q, FT, RAW$TCGA,
                as.numeric(mito$gsva_cov[PROLIF_COV, ID_T])),
  `SCAN-B` = .frame(ID_S, QS$Q, FS, RAW$`SCAN-B`,
                    as.numeric(sc$gsva_cov[PROLIF_COV, ID_S])))

COV <- list(
  TCGA     = list(m1 = c("PAM50", "purity", "leuko"),
                  m3 = c("PAM50", "purity", "leuko", "PROLIF")),
  `SCAN-B` = list(m1 = "PAM50",
                  m3 = c("PAM50", "PROLIF")))

.fit_groups <- function(dat, y, covars) {
  cols <- c(y, "quad", covars)
  dd <- as.data.frame(dat[stats::complete.cases(dat[, cols]), cols, drop = FALSE])
  names(dd)[1] <- "yv"
  cell_n <- as.integer(table(factor(dd$quad, levels = QLEV)))
  names(cell_n) <- QLEV
  empty <- list(ok = FALSE, n = nrow(dd), cell_n = cell_n, df = NA_real_,
                A = NULL, b = NULL, V = NULL)
  dd$quad <- droplevels(factor(dd$quad, levels = QLEV))
  for (cv in covars) if (is.factor(dd[[cv]])) dd[[cv]] <- droplevels(dd[[cv]])
  if (nlevels(dd$quad) < 2L) return(empty)
  f <- tryCatch(stats::lm(stats::reformulate(c("quad", covars), response = "yv"),
                          data = dd), error = function(e) NULL)
  if (is.null(f) || f$df.residual < 1L || anyNA(stats::coef(f))) return(empty)
  tt <- stats::delete.response(stats::terms(f))
  A <- vapply(QLEV, function(q) {
    if (!q %in% levels(dd$quad)) return(rep(NA_real_, length(stats::coef(f))))
    dq <- dd
    dq$quad <- factor(rep(q, nrow(dd)), levels = levels(dd$quad))
    colMeans(stats::model.matrix(tt, data = dq, xlev = f$xlevels,
                                 contrasts.arg = f$contrasts))
  }, numeric(length(stats::coef(f))))
  list(ok = TRUE, n = nrow(dd), cell_n = cell_n, df = f$df.residual,
       A = A, b = stats::coef(f), V = stats::vcov(f))
}
.lincomb <- function(fit, a) {
  if (!fit$ok || anyNA(a)) {
    return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_))
  }
  est <- sum(a * fit$b)
  se  <- sqrt(drop(t(a) %*% fit$V %*% a))
  tq  <- stats::qt(0.975, fit$df)
  c(est = est, se = se, lo = est - tq * se, hi = est + tq * se)
}

GROUPS <- list(); k <- 0L
for (coh in names(DAT)) {
  for (inst in names(INSTR)) {
    d0 <- DAT[[coh]]
    d0$quad <- d0[[paste0("quad_", inst)]]
    SETS <- list(list(model = "m1", subtype = "all", rows = rep(TRUE, nrow(d0))),
                 list(model = "m3", subtype = "all", rows = rep(TRUE, nrow(d0))))
    for (S_ in SETS) {
      dsub <- d0[S_$rows, , drop = FALSE]
      for (r in names(READOUTS)) {
        fit <- .fit_groups(dsub, r, COV[[coh]][[S_$model]])
        G <- t(vapply(QLEV, function(q) {
          if (!fit$ok) return(c(est = NA_real_, se = NA_real_,
                                lo = NA_real_, hi = NA_real_))
          .lincomb(fit, fit$A[, q])
        }, numeric(4)))
        key <- tibble::tibble(cohort = coh, instrument = inst,
                              readout = unname(READOUTS[[r]]), readout_col = r,
                              model = S_$model, subtype = S_$subtype)
        k <- k + 1L
        GROUPS[[k]] <- dplyr::bind_cols(
          key[rep(1L, length(QLEV)), ],
          tibble::tibble(quadrant = QLEV, n_cell = unname(fit$cell_n[QLEV]),
                         est = G[, "est"], se = G[, "se"],
                         lo = G[, "lo"], hi = G[, "hi"]))
      }
    }
  }
}
GROUPS    <- dplyr::bind_rows(GROUPS)

out <- list(
  groups          = GROUPS,
  analysis_frames = lapply(DAT, function(d)
    d %>% dplyr::select(sample_id, quad_gsva, quad_mitopps, PAM50, purity,
                        leuko, PROLIF, dplyr::all_of(names(READOUTS)))))

saveRDS(out, PATH_E34)
