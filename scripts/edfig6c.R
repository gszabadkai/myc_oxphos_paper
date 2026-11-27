# Draws Extended Data Fig. 6c and writes its source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E49        <- file.path(DIR_RESULTS, "e49_signature_and_fig4g.rds")
PATH_E48        <- file.path(DIR_RESULTS, "e48_separation_and_fig4g.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- "E55_raw_correlations_heatmap"

COHORTS   <- c("TCGA", "SCAN-B")
EXPOSURES <- c("OX_gsva", "OX_mitopps", "MYC_clean", "MYC_M_a", "MYC_entangled",
               "MYC_regulon", "PROLIF")
BAR_TITLE <- c("Spearman", "rho")
TITLE_LEAD <- 1.15 * 5
L_SCALE   <- 0.6
COL_GAP   <- 1.2

GROUPS <- list(Effectors = c("BAX", "BAK1", "BOK"),
               Activators = c("BID", "BBC3", "BCL2L11"),
               Sensitisers = c("BAD", "PMAIP1", "BMF", "BIK"),
               `Anti-apoptotic` = c("MCL1", "BCL2L2", "BCL2A1", "BCL2",
                                    "BCL2L1"))
FIFTEEN   <- unlist(GROUPS, use.names = FALSE)
SIG_ROW   <- "S6"
SIG_LABEL <- "Signature"
DIV_COLS <- c(neg = "#4A3525", zero = "#FAFAFA", pos = "#2A8A6D")
MM       <- 72 / 25.4
CELL_W   <- 26.71
CELL_H   <- 8.46
GAP      <- 0.8 * MM
GAP_SIG  <- 2 * GAP
FONT     <- "Helvetica"
PT_TXT   <- 5
PT_HEAD  <- 6
CAP      <- 0.718
DESC     <- 0.207
LAB_GAP  <- 1.2
GRP_GAP  <- 2.4
HEAD_GAP <- 2.4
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

HEAT_W_4G <- 6 * CELL_W + 2 * GAP
CELL_W6   <- (HEAT_W_4G - GAP) / (length(COHORTS) * length(EXPOSURES))

e49 <- readRDS(PATH_E49)
e48 <- readRDS(PATH_E48)
RAW <- as.data.frame(e49$raw_correlations)
V <- RAW %>% dplyr::filter(readout %in% c(FIFTEEN, SIG_ROW), exposure %in% EXPOSURES,
                           cohort %in% COHORTS)
EXPO_LABEL <- stats::setNames(levels(e48$displays$ed_a$x), EXPOSURES)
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
.layout_6c <- function(V) {
  rows <- tibble::tibble(readout = c(FIFTEEN, SIG_ROW),
                         group = c(rep(names(GROUPS), lengths(GROUPS)), SIG_LABEL)) %>%
    dplyr::mutate(k = dplyr::row_number(),
                  g = match(group, c(names(GROUPS), SIG_LABEL)),
                  label = ifelse(readout == SIG_ROW, SIG_LABEL, readout),
                  face = ifelse(readout == SIG_ROW, 1L, 3L),
                  role = ifelse(readout == SIG_ROW, "signature", "gene"))
  lab_w <- max(.text_w(.to_pdf(rows$label), PT_TXT, rows$face))
  col_w <- .text_w(.to_pdf(unname(EXPO_LABEL)), PT_TXT, 1L)
  X0 <- MARGIN[["left"]] + lab_w + LAB_GAP
  Y_COH <- MARGIN[["top"]] + CAP * PT_HEAD
  Y_LAB_TOP <- Y_COH + DESC * PT_HEAD + HEAD_GAP
  Y0 <- Y_LAB_TOP + max(col_w) + COL_GAP
  rows <- rows %>%
    dplyr::mutate(y = Y0 + (k - 1) * CELL_H + pmin(g - 1L, 3L) * GAP +
                    (g == 5L) * GAP_SIG)
  cols <- tidyr::expand_grid(cohort = COHORTS, exposure = EXPOSURES) %>%
    dplyr::mutate(c = match(cohort, COHORTS), e = match(exposure, EXPOSURES),
                  x = X0 + (c - 1) * (length(EXPOSURES) * CELL_W6 + GAP) +
                    (e - 1) * CELL_W6)
  X1 <- max(cols$x) + CELL_W6
  rects <- V %>%
    dplyr::inner_join(rows %>% dplyr::select(readout, y), by = "readout") %>%
    dplyr::inner_join(cols %>% dplyr::select(cohort, exposure, x),
                      by = c("cohort", "exposure")) %>%
    dplyr::arrange(match(readout, rows$readout), match(cohort, COHORTS),
                   match(exposure, EXPOSURES)) %>%
    dplyr::mutate(w = CELL_W6, h = CELL_H, fill = .fill_hex(rho, L_SCALE))
  grp <- rows %>% dplyr::filter(g <= 4L) %>% dplyr::group_by(group) %>%
    dplyr::summarise(mid = (min(y) + max(y) + CELL_H) / 2, .groups = "drop") %>%
    dplyr::arrange(match(group, names(GROUPS)))
  blocks <- cols %>% dplyr::group_by(cohort) %>%
    dplyr::summarise(x = (min(x) + max(x) + CELL_W6) / 2, .groups = "drop") %>%
    dplyr::arrange(match(cohort, COHORTS))
  L <- L_SCALE
  XG <- X1 + GRP_GAP
  XB <- XG + max(.text_w(c("Effectors", "Activators"), PT_TXT, 1L)) + KEY_GAP
  Y_TITLE <- Y0 + CAP * PT_TXT
  YB_TOP  <- Y_TITLE + TITLE_LEAD + DESC * PT_TXT + TITLE_GAP
  YB_BOT  <- YB_TOP + BAR_H
  TICKS   <- c(-L, -L / 2, 0, L / 2, L)
  y_tick  <- YB_BOT - (TICKS + L) / (2 * L) * BAR_H
  texts <- dplyr::bind_rows(
    .txt(rows$role, X0 - LAB_GAP, rows$y + CELL_H / 2 + CAP * PT_TXT / 2, "end",
         PT_TXT, rows$face, rows$label, key = rows$readout),
    .txt("group", XG, grp$mid + CAP * PT_TXT / 2, "start", PT_TXT, 1L,
         grp$group, key = grp$group),
    .txt("cohort", blocks$x, Y_COH, "middle", PT_HEAD, 1L, blocks$cohort,
         key = blocks$cohort),
    .txt("column", cols$x + CELL_W6 / 2 + CAP * PT_TXT / 2, Y0 - COL_GAP, "start",
         PT_TXT, 1L, unname(EXPO_LABEL[cols$exposure]),
         key = paste(cols$cohort, cols$exposure)),
    .txt("bar_title", XB, Y_TITLE + c(0, TITLE_LEAD), "start", PT_TXT, 1L, BAR_TITLE),
    .txt("tick", XB + BAR_W + TICKLAB_GAP, y_tick + CAP * PT_TXT / 2, "start",
         PT_TXT, 1L, sub("^-", MINUS_U, lab_signed(TICKS)),
         key = sprintf("%+.2f", TICKS))) %>%
    dplyr::mutate(rot = ifelse(role == "column", 90, 0),
                  label_pdf = .to_pdf(label_uni),
                  width = .text_w(label_pdf, size, face),
                  left = ifelse(rot == 90, x - CAP * size, x - unname(HJ[anchor]) * width),
                  right = ifelse(rot == 90, x + DESC * size,
                                 x - unname(HJ[anchor]) * width + width),
                  top = ifelse(rot == 90, y - width, y - CAP * size),
                  bottom = ifelse(rot == 90, y, y + DESC * size))
  bar <- tibble::tibble(x = XB, y = YB_TOP, w = BAR_W, h = BAR_H)
  stops <- tibble::tibble(offset = seq(0, 1, length.out = N_STOPS)) %>%
    dplyr::mutate(value = -L + offset * 2 * L, colour = .fill_hex(value, L))
  ticks <- dplyr::bind_rows(
    tibble::tibble(edge = "left", value = TICKS, x0 = XB, x1 = XB + TICK_LEN,
                   y0 = y_tick, y1 = y_tick),
    tibble::tibble(edge = "right", value = TICKS, x0 = XB + BAR_W - TICK_LEN,
                   x1 = XB + BAR_W, y0 = y_tick, y1 = y_tick))
  W <- max(texts$right, bar$x + bar$w) + MARGIN[["right"]]
  H <- max(rects$y + rects$h, YB_BOT, texts$bottom) + MARGIN[["bottom"]]
  list(L = L, rows = rows, cols = cols, rects = rects, texts = texts, bar = bar,
       stops = stops, ticks = ticks, size = c(W = W, H = H), x0 = X0, x1 = X1,
       y0 = Y0)
}
LAY <- .layout_6c(V)
.draw <- function(lay, variant) {
  H <- lay$size[["H"]]
  bp <- function(v) grid::unit(v, "bigpts")
  grid::grid.newpage()
  r <- lay$rects
  grid::grid.rect(x = bp(r$x), y = bp(H - r$y), width = bp(r$w),
                  height = bp(r$h), just = c("left", "top"),
                  gp = grid::gpar(fill = r$fill, col = NA))
  b <- lay$bar
  grid::grid.rect(x = bp(b$x), y = bp(H - b$y), width = bp(b$w),
                  height = bp(b$h), just = c("left", "top"),
                  gp = grid::gpar(col = NA, fill = grid::linearGradient(
                    colours = lay$stops$colour, stops = lay$stops$offset,
                    x1 = 0.5, y1 = 0, x2 = 0.5, y2 = 1)))
  tk <- lay$ticks
  grid::grid.segments(x0 = bp(tk$x0), y0 = bp(H - tk$y0), x1 = bp(tk$x1),
                      y1 = bp(H - tk$y1),
                      gp = grid::gpar(col = TICK_COL, lwd = TICK_LWD * 96 / 72,
                                      lineend = "butt"))
  tx <- lay$texts
  lab <- if (identical(variant, "pdf")) tx$label_pdf else tx$label_uni
  for (i in seq_len(nrow(tx))) {
    grid::grid.text(lab[i], x = bp(tx$x[i]), y = bp(H - tx$y[i]),
                    hjust = unname(HJ[tx$anchor[i]]), vjust = 0, rot = tx$rot[i],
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
stopifnot(file.copy(FILES[["pdf_outputs"]], here::here("output", "panels", "edfig6c.pdf"), overwrite = TRUE))

OUT <- list(
  values = V %>% dplyr::arrange(match(readout, c(FIFTEEN, SIG_ROW)),
                                match(cohort, COHORTS), match(exposure, EXPOSURES)))
utils::write.csv(OUT$values, here::here("source_data", "edfig6c.csv"), row.names = FALSE)
