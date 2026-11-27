# Draws Extended Data Fig. 6d and writes its source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))
source(here::here("R", "helpers", "gene_matrix.R"))

PATH_E34        <- file.path(DIR_RESULTS, "e34_quadrant_configuration.rds")
PATH_E46        <- file.path(DIR_RESULTS, "e46_fig4_quadrant_panels.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- "E56_quadrant_configuration_fifteen_genes"

COHORTS <- c("TCGA", "SCAN-B")
INSTRS  <- c("gsva", "mitopps")
HALF_TITLE <- c(gsva = "OXPHOS split by GSVA", mitopps = "OXPHOS split by mitoPPS")
EFFECTORS  <- c("BAX", "BAK1", "BOK")

PRIMING_PRO  <- c("BCL2L11", "BMF", "PMAIP1", "BBC3", "BID", "BAD", "BIK")
PRIMING_ANTI <- c("BCL2", "BCL2L1", "MCL1", "BCL2L2", "BCL2A1")
TWELVE <- c(PRIMING_PRO, PRIMING_ANTI)
QLEV <- c("Q1 MYC-low OXPHOS-low", "Q2 MYC-low OXPHOS-high",
          "Q3 MYC-high OXPHOS-low", "Q4 MYC-high OXPHOS-high")
COV <- list(
  TCGA     = list(m1 = c("PAM50", "purity", "leuko"),
                  m2 = c("purity", "leuko"),
                  m3 = c("PAM50", "purity", "leuko", "PROLIF")),
  `SCAN-B` = list(m1 = "PAM50",
                  m2 = character(0),
                  m3 = c("PAM50", "PROLIF")))
COL_Q <- c(QLEV[1], QLEV[3], QLEV[2], QLEV[4])

GROUPS <- list(Effectors = c("BAX", "BAK1", "BOK"),
               Activators = c("BID", "BBC3", "BCL2L11"),
               Sensitisers = c("BAD", "PMAIP1", "BMF", "BIK"),
               `Anti-apoptotic` = c("MCL1", "BCL2L2", "BCL2A1", "BCL2",
                                    "BCL2L1"))
FIFTEEN   <- unlist(GROUPS, use.names = FALSE)
DIV_COLS <- c(neg = "#4A3525", zero = "#FAFAFA", pos = "#2A8A6D")
MM       <- 72 / 25.4
CELL_H   <- 8.46
GAP      <- 0.8 * MM
FONT     <- "Helvetica"
PT_TXT   <- 5
PT_HEAD  <- 6
CAP      <- 0.718
DESC     <- 0.207
LAB_GAP  <- 1.2
COH_GAP  <- 1.2
GRP_GAP  <- 2.4
MARGIN   <- c(top = 1, right = 2.5, bottom = 1, left = 1) * MM
BAR_W    <- 2 * MM
BAR_H    <- 18 * MM
KEY_GAP  <- 1 * MM
TITLE_GAP <- 2.4
TICK_LEN <- 0.6 * MM
TICK_LWD <- 0.375
TICK_COL <- "#4D4D4D"
TICKLAB_GAP <- 3.0
N_STOPS  <- 41L
MINUS_U  <- intToUtf8(8722L)
SOFT_HY  <- intToUtf8(173L)
HJ <- c(start = 0, middle = 0.5, end = 1)

L_SCALE   <- 0.6
BAR_TITLE <- "z-score"
KEY_TEXT  <- c(m1 = "Signature", m3 = "proliferation adjusted")
STRIP_TITLE <- "Signature (SD)"
W_PAGE_PT <- 510
CGAP      <- 3 * GAP
HGAP      <- 8 * MM
HEAD_STEP <- 2.4 * MM
TITLE_STEP <- 3.0 * MM
S_GAP     <- 3 * MM
S_H       <- 24 * MM
S_TICKS   <- c(-0.6, -0.3, 0, 0.3, 0.6)
AX_GAP    <- 1.5
AX_TICK   <- 1 * MM
AX_LWD_PT <- 0.53
CI_PT     <- 0.6
NULL_COL  <- "#737373"; NULL_PT <- 0.5
CIRCLE_MM <- 1.05
CIRC_LW_PT <- 0.425
DOT_DX    <- 0.2
LINE5     <- 5 * 1.15

e34 <- readRDS(PATH_E34)
e46 <- readRDS(PATH_E46)
FR34 <- e34$analysis_frames
G34  <- as.data.frame(e34$groups)

sph <- readRDS(PATH_SCANB_PHENO)
.log2_rows <- function(path, ids, map, genes) {
  lin <- readRDS(path)
  G  <- log2(lin$mat[, ids, drop = FALSE] + 1)
  gr <- .gene_rows(genes, G, .symbol_resolver(rownames(G), map))
  gr$mat[genes, , drop = FALSE]
}
GENES_ALL <- c(TWELVE, EFFECTORS)
LOG2 <- list(
  TCGA     = .log2_rows(PATH_TCGA_LINEAR, FR34$TCGA$sample_id, NULL, GENES_ALL),
  `SCAN-B` = .log2_rows(PATH_SCANB_LINEAR, FR34$`SCAN-B`$sample_id, sph$symbol_map, GENES_ALL))
.blom <- function(x) {
  n <- length(x)
  z <- stats::qnorm((rank(x, ties.method = "average") - 0.375) / (n + 0.25))
  as.numeric(scale(z))
}
FRX <- stats::setNames(lapply(COHORTS, function(coh) {
  f <- FR34[[coh]]
  for (e in EFFECTORS) {
    f[[paste0("raw_g_", e)]] <- as.numeric(LOG2[[coh]][e, ])
    f[[paste0("g_", e)]] <- .blom(as.numeric(LOG2[[coh]][e, ]))
  }
  f
}), COHORTS)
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
.groups_of <- function(coh, inst, y, model) {
  d0 <- FRX[[coh]]
  d0$quad <- d0[[paste0("quad_", inst)]]
  fit <- .fit_groups(d0, y, COV[[coh]][[model]])
  G <- t(vapply(QLEV, function(q) .lincomb(fit, fit$A[, q]), numeric(4)))
  list(fit = fit, tab = tibble::tibble(cohort = coh, instrument = inst, readout_col = y,
                                       model = model, quadrant = QLEV,
                                       n_cell = unname(fit$cell_n[QLEV]),
                                       est = G[, "est"], se = G[, "se"], lo = G[, "lo"],
                                       hi = G[, "hi"]))
}
KEYS <- tidyr::expand_grid(cohort = COHORTS, instrument = INSTRS)
G2_OLD <- G34 %>% dplyr::filter(model == "m1", subtype == "all", readout_col %in% paste0("g_", TWELVE)) %>%
  dplyr::select(cohort, instrument, readout_col, quadrant, n_cell, est, se, lo, hi)
STRIP <- as.data.frame(e46$strip)
HM46 <- as.data.frame(e46$heatmap_cells)
EFF_FITS <- list()
EFF <- dplyr::bind_rows(lapply(seq_len(nrow(KEYS)), function(i)
  dplyr::bind_rows(lapply(EFFECTORS, function(e) {
    r <- .groups_of(KEYS$cohort[i], KEYS$instrument[i], paste0("g_", e), "m1")
    EFF_FITS[[paste(KEYS$cohort[i], KEYS$instrument[i], e)]] <<- r$fit
    r$tab %>% dplyr::mutate(gene = e)
  }))))
N_COH <- vapply(COHORTS, function(coh) sum(G2_OLD$n_cell[G2_OLD$cohort == coh &
                                                           G2_OLD$instrument == "gsva" &
                                                           G2_OLD$readout_col == "g_BAD"]),
                numeric(1))
.lm_of <- function(coh, inst, y) {
  d0 <- FRX[[coh]]
  d0$quad <- d0[[paste0("quad_", inst)]]
  covars <- COV[[coh]][["m1"]]
  cols <- c(y, "quad", covars)
  dd <- as.data.frame(d0[stats::complete.cases(d0[, cols]), cols, drop = FALSE])
  names(dd)[1] <- "yv"
  dd$quad <- droplevels(factor(dd$quad, levels = QLEV))
  for (cv in covars) if (is.factor(dd[[cv]])) dd[[cv]] <- droplevels(dd[[cv]])
  stats::lm(stats::reformulate(c("quad", covars), response = "yv"), data = dd)
}
EFF_LM <- list()
for (k in names(EFF_FITS)) {
  p <- strsplit(k, " ")[[1]]
  EFF_LM[[k]] <- .lm_of(paste(p[seq_len(length(p) - 2L)], collapse = " "),
                        p[length(p) - 1L], paste0("g_", p[length(p)]))
}
VAL <- dplyr::bind_rows(
  HM46 %>% dplyr::transmute(gene, cohort, instrument, quadrant, est, source = "E34, via E46"),
  EFF %>% dplyr::transmute(gene, cohort, instrument, quadrant, est, source = "E56, declared"))
.fill_hex <- function(v, L) {
  pal <- scales::pal_gradient_n(unname(DIV_COLS[c("neg", "zero", "pos")]),
                                values = scales::rescale(c(-L, 0, L)))
  toupper(pal(scales::rescale(scales::oob_squish(v, c(-L, L)), from = c(-L, L))))
}
lab_num <- function(x) {
  out <- format(x, big.mark = ",", scientific = FALSE, trim = TRUE,
                drop0trailing = TRUE)
  out[is.na(x)] <- NA_character_
  out
}
lab_signed <- function(x) {
  out <- lab_num(x)
  pos <- !is.na(x) & x > 0
  out[pos] <- paste0("+", out[pos])
  out
}
.to_pdf  <- function(u) gsub(MINUS_U, "-", gsub("-", SOFT_HY, u, fixed = TRUE),
                             fixed = TRUE)
.text_w <- function(s, size, face) {
  n <- length(s)
  size <- rep_len(size, n)
  face <- rep_len(face, n)
  prev <- grDevices::dev.cur()
  grDevices::pdf(NULL, family = FONT)
  cur <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(cur)
    if (prev > 1L) grDevices::dev.set(prev)
  }, add = TRUE)
  vapply(seq_len(n), function(i) grid::convertWidth(grid::grobWidth(
    grid::textGrob(s[i], gp = grid::gpar(fontfamily = FONT, fontsize = size[i],
                                         fontface = face[i]))),
    "bigpts", valueOnly = TRUE), numeric(1))
}
.txt <- function(role, x, y, anchor, size, face, label_uni,
                 ink = "#000000", key = NA_character_) {
  tibble::tibble(role = role, x = x, y = y, anchor = anchor, size = size,
                 face = as.integer(face), label_uni = label_uni, ink = ink,
                 key = key)
}
.layout_6d <- function(VAL, STRIP) {
  L <- L_SCALE
  rows <- tibble::tibble(gene = FIFTEEN, group = rep(names(GROUPS), lengths(GROUPS))) %>%
    dplyr::mutate(k = dplyr::row_number(), g = match(group, names(GROUPS)))
  lab_w <- max(.text_w(rows$gene, PT_TXT, 3L))
  ytick_lab <- sub("^-", MINUS_U, lab_signed(S_TICKS))
  ytick_w <- max(.text_w(.to_pdf(ytick_lab), PT_TXT, 1L))
  y_zone <- AX_GAP + AX_TICK + LAB_GAP + ytick_w + 2 + (CAP + DESC) * PT_HEAD
  LEFT <- max(lab_w + LAB_GAP, y_zone)
  X0 <- MARGIN[["left"]] + LEFT
  grp_w12 <- max(.text_w(c("Effectors", "Activators"), PT_TXT, 1L))
  bar_tick_lab <- sub("^-", MINUS_U, lab_signed(c(-L, -L / 2, 0, L / 2, L)))
  bar_tick_w <- max(.text_w(.to_pdf(bar_tick_lab), PT_TXT, 1L))
  RIGHT <- GRP_GAP + grp_w12 + KEY_GAP + BAR_W + TICKLAB_GAP + bar_tick_w
  CW <- (W_PAGE_PT - MARGIN[["left"]] - LEFT - RIGHT - MARGIN[["right"]] -
           4 * GAP - 2 * CGAP - HGAP) / 16
  HALF_W <- 8 * CW + 2 * GAP + CGAP
  cols <- tidyr::expand_grid(instrument = INSTRS, cohort = COHORTS, quadrant = COL_Q) %>%
    dplyr::mutate(h = match(instrument, INSTRS), c = match(cohort, COHORTS),
                  j = match(quadrant, COL_Q),
                  x = X0 + (h - 1) * (HALF_W + HGAP) + (c - 1) * (4 * CW + GAP + CGAP) +
                    (j - 1) * CW + (j >= 3) * GAP)
  X1 <- max(cols$x) + CW
  Y_T1 <- MARGIN[["top"]] + CAP * PT_HEAD
  Y_T2 <- Y_T1 + TITLE_STEP
  Y_T3 <- Y_T2 + HEAD_STEP
  Y0 <- Y_T3 + DESC * PT_TXT + COH_GAP
  rows <- rows %>% dplyr::mutate(y = Y0 + (k - 1) * CELL_H + (g - 1) * GAP)
  YH1 <- max(rows$y) + CELL_H
  rects <- VAL %>%
    dplyr::inner_join(rows %>% dplyr::select(gene, y), by = "gene") %>%
    dplyr::inner_join(cols %>% dplyr::select(instrument, cohort, quadrant, x),
                      by = c("instrument", "cohort", "quadrant")) %>%
    dplyr::arrange(match(gene, FIFTEEN), match(instrument, INSTRS), match(cohort, COHORTS),
                   match(quadrant, COL_Q)) %>%
    dplyr::mutate(w = CW, h = CELL_H, fill = .fill_hex(est, L))
  YLIM <- ceiling(max(abs(c(STRIP$lo, STRIP$hi))) * 10 - 1e-9) / 10
  Y_S0 <- YH1 + S_GAP
  Y_S1 <- Y_S0 + S_H
  .ys <- function(v) Y_S0 + (YLIM - v) / (2 * YLIM) * S_H
  dots <- STRIP %>% dplyr::select(-x) %>%
    dplyr::inner_join(cols %>% dplyr::select(instrument, cohort, quadrant, x),
                      by = c("instrument", "cohort", "quadrant")) %>%
    dplyr::mutate(xd = x + CW / 2 + ifelse(model == "m1", -1, 1) * DOT_DX * CW,
                  yd = .ys(est), y_lo = .ys(lo), y_hi = .ys(hi),
                  filled = model == "m1")
  halves <- cols %>% dplyr::group_by(instrument) %>%
    dplyr::summarise(x0 = min(x), x1 = max(x) + CW, .groups = "drop") %>%
    dplyr::arrange(match(instrument, INSTRS))
  axes <- halves %>% dplyr::mutate(xa = x0 - AX_GAP, ya0 = .ys(YLIM), ya1 = .ys(-YLIM))
  yticks <- tidyr::expand_grid(instrument = INSTRS, v = S_TICKS) %>%
    dplyr::left_join(axes %>% dplyr::select(instrument, xa), by = "instrument") %>%
    dplyr::mutate(x0 = xa - AX_TICK, x1 = xa, y = .ys(v))
  zeros <- halves %>% dplyr::mutate(y = .ys(0))
  Y_M1 <- Y_S1 + 1.5 * MM + CAP * PT_TXT
  Y_M2 <- Y_M1 + LINE5
  Y_K <- Y_M2 + DESC * PT_TXT + 2.5 * MM + CAP * PT_TXT
  CIRC_PT <- CIRCLE_MM * MM
  key_x1 <- X0 + CIRC_PT / 2
  key_t1 <- X0 + CIRC_PT + 0.8 * MM
  key_x2 <- key_t1 + .text_w(KEY_TEXT[["m1"]], PT_TXT, 1L) + 3 * MM + CIRC_PT / 2
  key_t2 <- key_x2 + CIRC_PT / 2 + 0.8 * MM
  keys <- tibble::tibble(model = c("m1", "m3"), xd = c(key_x1, key_x2),
                         yd = Y_K - CAP * PT_TXT / 2, filled = c(TRUE, FALSE))
  XG <- X1 + GRP_GAP
  XB <- XG + grp_w12 + KEY_GAP
  Y_TITLE <- Y0 + CAP * PT_TXT
  YB_TOP  <- Y_TITLE + DESC * PT_TXT + TITLE_GAP
  YB_BOT  <- YB_TOP + BAR_H
  TICKS   <- c(-L, -L / 2, 0, L / 2, L)
  y_tick  <- YB_BOT - (TICKS + L) / (2 * L) * BAR_H
  grp <- rows %>% dplyr::group_by(group) %>%
    dplyr::summarise(mid = (min(y) + max(y) + CELL_H) / 2, .groups = "drop") %>%
    dplyr::arrange(match(group, names(GROUPS)))
  coh_mid <- cols %>% dplyr::group_by(instrument, cohort) %>%
    dplyr::summarise(x = (min(x) + max(x) + CW) / 2, .groups = "drop")
  ox_mid <- cols %>% dplyr::mutate(ox = ifelse(j <= 2, "OXPHOS low", "OXPHOS high")) %>%
    dplyr::group_by(instrument, cohort, ox) %>%
    dplyr::summarise(x = (min(x) + max(x) + CW) / 2, .groups = "drop")
  n_lab <- c(TCGA = paste0("TCGA (n = ", format(N_COH[["TCGA"]], big.mark = ","), ")"),
             `SCAN-B` = paste0("SCAN-B (n = ", format(N_COH[["SCAN-B"]], big.mark = ","), ")"))
  myc <- cols %>% dplyr::mutate(xc = x + CW / 2,
                                lvl = ifelse(grepl("MYC-low", quadrant), "low", "high"))
  y_mid <- (Y_S0 + Y_S1) / 2
  x_ytitle <- axes$xa[1] - AX_TICK - LAB_GAP - ytick_w - 2 - DESC * PT_HEAD
  texts <- dplyr::bind_rows(
    .txt("gene", X0 - LAB_GAP, rows$y + CELL_H / 2 + CAP * PT_TXT / 2, "end", PT_TXT, 3L,
         rows$gene, key = rows$gene),
    .txt("group", XG, grp$mid + CAP * PT_TXT / 2, "start", PT_TXT, 1L, grp$group,
         key = grp$group),
    .txt("split", (halves$x0 + halves$x1) / 2, Y_T1, "middle", PT_HEAD, 1L,
         unname(HALF_TITLE[halves$instrument]), key = halves$instrument),
    .txt("cohort", coh_mid$x, Y_T2, "middle", PT_HEAD, 1L, unname(n_lab[coh_mid$cohort]),
         key = paste(coh_mid$instrument, coh_mid$cohort)),
    .txt("oxphos", ox_mid$x, Y_T3, "middle", PT_TXT, 1L, ox_mid$ox,
         key = paste(ox_mid$instrument, ox_mid$cohort, ox_mid$ox)),
    .txt("myc", myc$xc, Y_M1, "middle", PT_TXT, 1L, "MYC",
         key = paste(myc$instrument, myc$cohort, myc$quadrant, "1")),
    .txt("myc", myc$xc, Y_M2, "middle", PT_TXT, 1L, myc$lvl,
         key = paste(myc$instrument, myc$cohort, myc$quadrant, "2")),
    .txt("ytick", axes$xa[1] - AX_TICK - LAB_GAP, .ys(S_TICKS) + CAP * PT_TXT / 2, "end",
         PT_TXT, 1L, ytick_lab, key = sprintf("%+.1f", S_TICKS)),
    .txt("ytitle", x_ytitle, y_mid, "middle", PT_HEAD, 1L, STRIP_TITLE),
    .txt("key", c(key_t1, key_t2), Y_K, "start", PT_TXT, 1L, unname(KEY_TEXT),
         key = names(KEY_TEXT)),
    .txt("bar_title", XB, Y_TITLE, "start", PT_TXT, 1L, BAR_TITLE),
    .txt("tick", XB + BAR_W + TICKLAB_GAP, y_tick + CAP * PT_TXT / 2, "start", PT_TXT, 1L,
         bar_tick_lab, key = sprintf("%+.2f", TICKS))) %>%
    dplyr::mutate(rot = ifelse(role == "ytitle", 90, 0),
                  label_pdf = .to_pdf(label_uni),
                  width = .text_w(label_pdf, size, face),
                  left = ifelse(rot == 90, x - CAP * size, x - unname(HJ[anchor]) * width),
                  right = ifelse(rot == 90, x + DESC * size, x - unname(HJ[anchor]) * width + width),
                  top = ifelse(rot == 90, y - width / 2, y - CAP * size),
                  bottom = ifelse(rot == 90, y + width / 2, y + DESC * size))
  bar <- tibble::tibble(x = XB, y = YB_TOP, w = BAR_W, h = BAR_H)
  stops <- tibble::tibble(offset = seq(0, 1, length.out = N_STOPS)) %>%
    dplyr::mutate(value = -L + offset * 2 * L, colour = .fill_hex(value, L))
  bticks <- dplyr::bind_rows(
    tibble::tibble(edge = "left", value = TICKS, x0 = XB, x1 = XB + TICK_LEN,
                   y0 = y_tick, y1 = y_tick),
    tibble::tibble(edge = "right", value = TICKS, x0 = XB + BAR_W - TICK_LEN,
                   x1 = XB + BAR_W, y0 = y_tick, y1 = y_tick))
  W <- max(texts$right, bar$x + bar$w) + MARGIN[["right"]]
  H <- max(rects$y + rects$h, YB_BOT, texts$bottom, Y_K + DESC * PT_TXT) + MARGIN[["bottom"]]
  list(L = L, CW = CW, YLIM = YLIM, rows = rows, cols = cols, rects = rects, dots = dots,
       keys = keys, axes = axes, yticks = yticks, zeros = zeros, texts = texts, bar = bar,
       stops = stops, bticks = bticks, size = c(W = W, H = H), x0 = X0, x1 = X1, y0 = Y0,
       strip = c(top = Y_S0, bottom = Y_S1))
}
LAY <- .layout_6d(VAL, STRIP)
.draw <- function(lay, variant) {
  H <- lay$size[["H"]]
  bp <- function(v) grid::unit(v, "bigpts")
  lwd <- function(pt) pt * 96 / 72
  grid::grid.newpage()
  r <- lay$rects
  grid::grid.rect(x = bp(r$x), y = bp(H - r$y), width = bp(r$w), height = bp(r$h),
                  just = c("left", "top"), gp = grid::gpar(fill = r$fill, col = NA))
  b <- lay$bar
  grid::grid.rect(x = bp(b$x), y = bp(H - b$y), width = bp(b$w), height = bp(b$h),
                  just = c("left", "top"),
                  gp = grid::gpar(col = NA, fill = grid::linearGradient(
                    colours = lay$stops$colour, stops = lay$stops$offset,
                    x1 = 0.5, y1 = 0, x2 = 0.5, y2 = 1)))
  tk <- lay$bticks
  grid::grid.segments(x0 = bp(tk$x0), y0 = bp(H - tk$y0), x1 = bp(tk$x1), y1 = bp(H - tk$y1),
                      gp = grid::gpar(col = TICK_COL, lwd = lwd(TICK_LWD), lineend = "butt"))
  z <- lay$zeros
  grid::grid.segments(x0 = bp(z$x0), y0 = bp(H - z$y), x1 = bp(z$x1), y1 = bp(H - z$y),
                      gp = grid::gpar(col = NULL_COL, lwd = lwd(NULL_PT), lineend = "butt"))
  a <- lay$axes
  grid::grid.segments(x0 = bp(a$xa), y0 = bp(H - a$ya0), x1 = bp(a$xa), y1 = bp(H - a$ya1),
                      gp = grid::gpar(col = "black", lwd = lwd(AX_LWD_PT), lineend = "butt"))
  yt <- lay$yticks
  grid::grid.segments(x0 = bp(yt$x0), y0 = bp(H - yt$y), x1 = bp(yt$x1), y1 = bp(H - yt$y),
                      gp = grid::gpar(col = "black", lwd = lwd(AX_LWD_PT), lineend = "butt"))
  d <- lay$dots
  grid::grid.segments(x0 = bp(d$xd), y0 = bp(H - d$y_lo), x1 = bp(d$xd), y1 = bp(H - d$y_hi),
                      gp = grid::gpar(col = "black", lwd = lwd(CI_PT), lineend = "butt"))
  circ <- dplyr::bind_rows(d %>% dplyr::select(xd, yd, filled), lay$keys %>% dplyr::select(xd, yd, filled))
  r_path <- (CIRCLE_MM * MM - CIRC_LW_PT) / 2
  grid::grid.circle(x = bp(circ$xd), y = bp(H - circ$yd), r = bp(r_path),
                    gp = grid::gpar(fill = ifelse(circ$filled, "black", "white"), col = "black",
                                    lwd = lwd(CIRC_LW_PT)))
  tx <- lay$texts
  lab <- if (identical(variant, "pdf")) tx$label_pdf else tx$label_uni
  for (i in seq_len(nrow(tx))) {
    vj <- if (tx$rot[i] == 90) 0 else 0
    grid::grid.text(lab[i], x = bp(tx$x[i]), y = bp(H - tx$y[i]),
                    hjust = if (tx$rot[i] == 90) 0.5 else unname(HJ[tx$anchor[i]]),
                    vjust = vj, rot = tx$rot[i],
                    gp = grid::gpar(fontfamily = FONT, fontsize = tx$size[i],
                                    fontface = tx$face[i], col = tx$ink[i]))
  }
  invisible(TRUE)
}
.write_pdf <- function(lay, file, title) {
  grDevices::pdf(file, width = lay$size[["W"]] / 72, height = lay$size[["H"]] / 72,
                 family = FONT, useDingbats = FALSE, compress = FALSE, title = title)
  on.exit(grDevices::dev.off(), add = TRUE)
  .draw(lay, "pdf")
}
FILES <- c(
  pdf_outputs = file.path(OUT_FIGURES, paste0(FIG_STEM, ".pdf")))
for (f in FILES[c("pdf_outputs")]) .write_pdf(LAY, f, FIG_STEM)
stopifnot(file.copy(FILES[["pdf_outputs"]], here::here("output", "panels", "edfig6d.pdf"), overwrite = TRUE))

utils::write.csv(VAL, here::here("source_data", "edfig6d.csv"), row.names = FALSE)
