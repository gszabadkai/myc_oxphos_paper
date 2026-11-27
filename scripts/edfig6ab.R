# Draws Extended Data Fig. 6a and 6b and writes their source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E48        <- file.path(DIR_RESULTS, "e48_separation_and_fig4g.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- c(a = "E53_score_correlations_half_width",
              b = "E53_bcl2l1_against_bbc3_half_width")

PT_EPS   <- 0.001
PT_TXT   <- 5
PT_TITLE <- 6
CAP_EM   <- 0.718
SOFT_HY  <- intToUtf8(173L)

BANDS     <- c("below 0.60", "0.60 to 0.80", "0.80 or above")
BAND_FILL <- c("below 0.60" = "#F0F0F0", "0.60 to 0.80" = "#BDBDBD",
               "0.80 or above" = "#636363")
BAND_INK  <- c("below 0.60" = "black", "0.60 to 0.80" = "black",
               "0.80 or above" = "white")
KEY_TITLE   <- "Spearman rho, absolute"
STRIP_TITLE <- "Neoadjuvant cohorts, reference MYC score vs proliferation"
TITLE_A <- c(TCGA = "TCGA-BRCA (n = 938)", `SCAN-B` = "SCAN-B (n = 3,143)")
CELL       <- 4.6
TILE_LW    <- 0.35
M_EDGE     <- 1
G_ROWLAB   <- 1
G_TRI      <- 3
G_TITLE    <- 1.2
G_COLLAB   <- 1
COL_ROT    <- 40
G_KEY      <- 2.5
KEY_SQ     <- 3
G_KEY_T    <- 2
G_SQ_TXT   <- 1
G_KEY_IT   <- 3
G_STRIP    <- 2.5
G_STRIP_T  <- 1.2
G_GSE      <- 1
G_STRIP_IT <- 4

COL_OX <- "#009E73"
KEY_B <- tibble::tribble(
  ~key,             ~text,                    ~col,    ~fill,   ~shape,
  "bcl2l1_without", "BCL2L1",                 COL_OX,  "white", 21,
  "bcl2l1_with",    "proliferation adjusted", COL_OX,  COL_OX,  21,
  "bbc3_without",   "BBC3",                   COL_OX,  "white", 23,
  "bbc3_with",      "proliferation adjusted", COL_OX,  COL_OX,  23,
  "diff_without",   "Difference",             "black", "white", 21,
  "diff_with",      "proliferation adjusted", "black", "black", 21)
BLOCK_ORDER <- c("TCGA gsva", "TCGA mitopps", "SCAN-B gsva", "SCAN-B mitopps")
ROW_LAB_B <- c(`TCGA gsva` = "TCGA: OXPHOS level", `TCGA mitopps` = "TCGA: OXPHOS priority",
               `SCAN-B gsva` = "SCAN-B: OXPHOS level",
               `SCAN-B mitopps` = "SCAN-B: OXPHOS priority")
X_TITLE_B <- c(coef = "OXPHOS association, MYC activity\nheld fixed (SD per SD)",
               diff = "BCL2L1 minus BBC3\n(bootstrap 95% CI)")
X_LIM_B  <- list(coef = c(-0.1, 0.6), diff = c(-0.1, 0.3))
X_STEP_B <- 0.2
MM_PER_X <- 54
PANEL_H_B <- 35
Y_PAD_B  <- 0.4
ZERO_COL <- "grey45"; ZERO_LW <- 0.3
CI_LW    <- 0.4
CONN_LW  <- 0.3; CONN_ALPHA <- 0.6
PT_SIZE  <- 1.5; PT_STROKE <- 0.45
TITLE_GAP <- 2.4
TITLE_LH <- TITLE_GAP / (1.2 * PT_TITLE * 25.4 / 72)

e48 <- readRDS(PATH_E48)
TILE   <- as.data.frame(e48$displays$ed_a)
TILE39 <- as.data.frame(e48$displays$ed_a_e39)
PF_B   <- as.data.frame(e48$displays$ed_b_coefficients)
PF_BD  <- as.data.frame(e48$displays$ed_b_difference)

VAR_ORDER <- levels(TILE$x)
COLS_A <- VAR_ORDER[1:6]
ROWS_A <- VAR_ORDER[2:7]
GSE    <- rev(levels(TILE39$y))

ROW_Y_B <- stats::setNames(-1.2 * seq_along(BLOCK_ORDER), BLOCK_ORDER)

NM_FONT      <- "Helvetica"
NM_TXT       <- getOption("natmetab.txt", 6)
NM_TXT_TITLE <- getOption("natmetab.txt_title", 7)
NM_LINE      <- 0.25

pt <- function(x) x / ggplot2::.pt

lab_num <- function(x) {
  out <- format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  out[is.na(x)] <- NA_character_
  out
}

.nm_axis <- function(step, top, bottom, minor) {
  unit <- if (minor) step / 2 else step
  r  <- function(x) round(x, 10)
  lo <- r(floor(bottom / unit + 1e-9) * unit)
  hi <- r(ceiling(top / unit - 1e-9) * unit)
  list(limits = c(lo, hi),
       breaks = r(seq(ceiling(lo / step - 1e-9) * step, hi + 1e-9 * step, by = step)),
       minor_breaks = if (minor) r(seq(lo, hi + 1e-9 * unit, by = unit)) else NULL,
       guide = ggplot2::guide_axis(minor.ticks = minor))
}

scale_x_nm <- function(step, top, bottom = 0, minor = FALSE, labels = lab_num, ...) {
  a <- .nm_axis(step, top, bottom, minor)
  ggplot2::scale_x_continuous(limits = a$limits, breaks = a$breaks, minor_breaks = a$minor_breaks,
                              guide = a$guide, expand = c(0, 0), labels = labels, ...)
}

theme_nm <- function(legend = "none", txt = NM_TXT, txt_title = NM_TXT_TITLE, line = NM_LINE) {
  ggplot2::theme_classic(base_size = txt_title, base_family = NM_FONT) +
    ggplot2::theme(
      text              = ggplot2::element_text(colour = "black"),
      axis.text         = ggplot2::element_text(size = txt, colour = "black"),
      axis.title        = ggplot2::element_text(size = txt_title, colour = "black"),
      axis.line         = ggplot2::element_line(linewidth = line, colour = "black"),
      axis.ticks        = ggplot2::element_line(linewidth = line, colour = "black"),
      axis.ticks.length = ggplot2::unit(1, "mm"),
      axis.minor.ticks.length = ggplot2::rel(0.5),
      legend.text       = ggplot2::element_text(size = txt),
      legend.title      = ggplot2::element_text(size = txt),
      legend.key.size   = ggplot2::unit(3, "mm"),
      legend.key.spacing.y = ggplot2::unit(0.4, "mm"),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = ggplot2::unit(2, "mm"),
      legend.position   = legend,
      strip.text        = ggplot2::element_text(size = txt_title),
      strip.background  = ggplot2::element_blank(),
      plot.title        = ggplot2::element_blank(),
      plot.subtitle     = ggplot2::element_blank(),
      plot.caption      = ggplot2::element_blank(),
      plot.margin       = ggplot2::margin(1, 2.5, 1, 1, "mm"))
}

.txt_mm <- function(labels, size_pt) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  t(vapply(labels, function(s) {
    g <- grid::textGrob(s, gp = grid::gpar(fontsize = size_pt, fontfamily = NM_FONT))
    c(w = grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE),
      h = grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE),
      d = grid::convertHeight(grid::grobDescent(g), "mm", valueOnly = TRUE))
  }, numeric(3)))
}
CAP_MM <- function(size_pt) CAP_EM * size_pt * 25.4 / 72
.pdf_lab <- function(s) gsub("-", SOFT_HY, s, fixed = TRUE)

TTL_PDF <- .pdf_lab(TITLE_A)
M_ROW  <- .txt_mm(ROWS_A, PT_TXT)
M_COL  <- .txt_mm(COLS_A, PT_TXT)
M_TTL  <- .txt_mm(TTL_PDF, PT_TITLE)
M_BAND <- .txt_mm(BANDS, PT_TXT)
M_KT   <- .txt_mm(KEY_TITLE, PT_TITLE)
M_ST   <- .txt_mm(STRIP_TITLE, PT_TITLE)
M_GSE  <- .txt_mm(GSE, PT_TXT)

TH <- COL_ROT * pi / 180
X_RL  <- M_EDGE + max(M_ROW[, "w"])
X_TRI <- c(TCGA = X_RL + G_ROWLAB)
X_TRI[["SCAN-B"]] <- X_TRI[["TCGA"]] + length(COLS_A) * CELL + G_TRI
COL_X <- lapply(X_TRI, function(x0) x0 + (seq_along(COLS_A) - 0.5) * CELL)
O_TITLE  <- M_EDGE + CAP_MM(PT_TITLE)
O_MTOP   <- O_TITLE + G_TITLE
O_MBOT   <- O_MTOP + length(ROWS_A) * CELL
O_ANCHOR <- O_MBOT + G_COLLAB
DROP_COL <- M_COL[, "w"] * sin(TH) + (M_COL[, "h"] / 2 + M_COL[, "d"]) * cos(TH)
O_LOW    <- O_ANCHOR + max(DROP_COL)
O_KEY    <- O_LOW + G_KEY + KEY_SQ / 2
O_STITLE <- O_KEY + KEY_SQ / 2 + G_STRIP + CAP_MM(PT_TITLE)
O_STILE  <- O_STITLE + G_STRIP_T
H_NEED_A <- O_STILE + CELL + M_EDGE

KX_SQ <- numeric(length(BANDS)); KX_LAB <- numeric(length(BANDS))
x <- M_EDGE + M_KT[1, "w"] + G_KEY_T
for (i in seq_along(BANDS)) {
  KX_SQ[i]  <- x
  KX_LAB[i] <- x + KEY_SQ + G_SQ_TXT
  x <- KX_LAB[i] + M_BAND[i, "w"] + G_KEY_IT
}
SX_LAB <- numeric(length(GSE)); SX_TILE <- numeric(length(GSE))
x <- M_EDGE
for (i in seq_along(GSE)) {
  SX_LAB[i]  <- x + M_GSE[i, "w"]
  SX_TILE[i] <- SX_LAB[i] + G_GSE
  x <- SX_TILE[i] + CELL + G_STRIP_IT
}

ANCHOR_X <- unlist(COL_X, use.names = FALSE)
LAB_H <- rep(M_COL[, "h"], length(COL_X))
LAB_D <- rep(M_COL[, "d"], length(COL_X))
RIGHT_A <- max(X_TRI[["SCAN-B"]] + length(COLS_A) * CELL,
               ANCHOR_X + (LAB_H / 2 + LAB_D) * sin(TH),
               X_TRI + length(COLS_A) * CELL / 2 + M_TTL[, "w"] / 2,
               KX_LAB[length(BANDS)] + M_BAND[length(BANDS), "w"],
               SX_TILE[length(GSE)] + CELL, M_EDGE + M_ST[1, "w"])
W_NEED_A <- RIGHT_A + M_EDGE

PAGE_PT_A <- as.integer(ceiling(c(w = W_NEED_A, h = H_NEED_A) * 72 / 25.4 - 1e-9))
names(PAGE_PT_A) <- c("w", "h")
PAGE_A <- (PAGE_PT_A + PT_EPS) * 25.4 / 72
.Y <- function(o) PAGE_A[["h"]] - o

ROW_YC <- stats::setNames(.Y(O_MTOP + (seq_along(ROWS_A) - 0.5) * CELL), ROWS_A)
CELLS_A <- dplyr::bind_rows(
  tibble::tibble(part = "triangle", cohort = TILE$cohort,
                 row = as.character(TILE$y), col = as.character(TILE$x),
                 rho = TILE$rho, label = TILE$label, band = as.character(TILE$band),
                 xc = vapply(seq_len(nrow(TILE)), function(i)
                   COL_X[[TILE$cohort[i]]][match(as.character(TILE$x[i]), COLS_A)],
                   numeric(1)),
                 yc = unname(ROW_YC[as.character(TILE$y)])),
  tibble::tibble(part = "neoadjuvant", cohort = TILE39$cohort, row = NA_character_,
                 col = NA_character_, rho = TILE39$rho, label = TILE39$label,
                 band = as.character(TILE39$band),
                 xc = SX_TILE[match(TILE39$cohort, GSE)] + CELL / 2,
                 yc = .Y(O_STILE + CELL / 2)))
KEYSQ <- tibble::tibble(band = BANDS, xc = KX_SQ + KEY_SQ / 2, yc = .Y(O_KEY))

.on_base <- function(id, lab_pdf, lab_png, size_pt, x, y_base, hjust) {
  tibble::tibble(id = id, label_pdf = lab_pdf, label_png = lab_png, size_pt = size_pt,
                 x = x, y = y_base, y_base = y_base, hjust = hjust, vjust = 0, angle = 0)
}
TEXT_A <- dplyr::bind_rows(
  .on_base("title", TTL_PDF, unname(TITLE_A), PT_TITLE,
           X_TRI + length(COLS_A) * CELL / 2, .Y(O_TITLE), 0.5),
  .on_base("row", ROWS_A, ROWS_A, PT_TXT, X_RL, unname(ROW_YC) - CAP_MM(PT_TXT) / 2, 1),
  .on_base("key_title", KEY_TITLE, KEY_TITLE, PT_TITLE, M_EDGE,
           .Y(O_KEY) - CAP_MM(PT_TITLE) / 2, 0),
  .on_base("key", BANDS, BANDS, PT_TXT, KX_LAB, .Y(O_KEY) - CAP_MM(PT_TXT) / 2, 0),
  .on_base("strip_title", STRIP_TITLE, STRIP_TITLE, PT_TITLE, M_EDGE, .Y(O_STITLE), 0),
  .on_base("cohort", GSE, GSE, PT_TXT, SX_LAB, .Y(O_STILE + CELL / 2) - CAP_MM(PT_TXT) / 2, 1),
  tibble::tibble(id = "column", label_pdf = rep(COLS_A, length(COL_X)),
                 label_png = rep(COLS_A, length(COL_X)), size_pt = PT_TXT,
                 x = ANCHOR_X, y = .Y(O_ANCHOR), y_base = NA_real_,
                 hjust = 1, vjust = 0.5, angle = COL_ROT)) %>%
  dplyr::mutate(size_gg = pt(size_pt))

.panel_a <- function(variant) {
  tx <- TEXT_A
  tx$label <- tx[[paste0("label_", variant)]]
  ggplot2::ggplot() +
    ggplot2::geom_tile(data = CELLS_A, ggplot2::aes(x = xc, y = yc, fill = band),
                       width = CELL, height = CELL, colour = "white", linewidth = TILE_LW) +
    ggplot2::geom_tile(data = KEYSQ, ggplot2::aes(x = xc, y = yc, fill = band),
                       width = KEY_SQ, height = KEY_SQ) +
    ggplot2::geom_text(data = CELLS_A, ggplot2::aes(x = xc, y = yc, label = label,
                                                    colour = band),
                       size = pt(PT_TXT), family = NM_FONT) +
    ggplot2::geom_text(data = tx, ggplot2::aes(x = x, y = y, label = label, hjust = hjust,
                                               vjust = vjust, angle = angle,
                                               size = size_gg),
                       family = NM_FONT, colour = "black") +
    ggplot2::scale_fill_manual(values = BAND_FILL, guide = "none") +
    ggplot2::scale_colour_manual(values = BAND_INK, guide = "none") +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(limits = c(0, PAGE_A[["w"]]), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, PAGE_A[["h"]]), expand = c(0, 0)) +
    ggplot2::coord_fixed(ratio = 1, clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0), legend.position = "none")
}
PANEL_A <- list(pdf = .panel_a("pdf"))

K_COL   <- stats::setNames(KEY_B$col, KEY_B$key)
K_FILL  <- stats::setNames(KEY_B$fill, KEY_B$key)
K_SHAPE <- stats::setNames(KEY_B$shape, KEY_B$key)
K_TEXT  <- stats::setNames(KEY_B$text, KEY_B$key)
FR_B  <- PF_B %>% dplyr::mutate(key = factor(as.character(key), levels = KEY_B$key))
FR_BD <- PF_BD %>% dplyr::mutate(key = factor(as.character(key), levels = KEY_B$key))
YL_B <- c(min(FR_B$y_mark, FR_BD$y_mark) - Y_PAD_B, max(FR_B$y_mark, FR_BD$y_mark) + Y_PAD_B)

.conn <- function(fr, pairs) {
  dplyr::bind_rows(lapply(pairs, function(pr) {
    a <- fr[as.character(fr$key) == pr[1], ]
    b <- fr[as.character(fr$key) == pr[2], ]
    m <- match(a$block, b$block)
    tibble::tibble(pair = pr[1], block = a$block, x = a$est, xend = b$est[m],
                   y = a$y_mark, yend = b$y_mark[m])
  }))
}
CN_B  <- .conn(FR_B, list(c("bcl2l1_without", "bcl2l1_with"), c("bbc3_without", "bbc3_with")))
CN_BD <- .conn(FR_BD, list(c("diff_without", "diff_with")))

.forest_b <- function(fr, cn, conn_col, xlim, x_title, y_labels, legend) {
  p <- ggplot2::ggplot(fr) +
    ggplot2::geom_vline(xintercept = 0, colour = ZERO_COL, linewidth = ZERO_LW) +
    ggplot2::geom_segment(data = cn, ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
                          colour = conn_col, linewidth = CONN_LW, alpha = CONN_ALPHA,
                          inherit.aes = FALSE) +
    ggplot2::geom_segment(ggplot2::aes(x = lo, xend = hi, y = y_mark, yend = y_mark,
                                       colour = key),
                          linewidth = CI_LW, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(x = est, y = y_mark, colour = key, fill = key,
                                     shape = key),
                        size = PT_SIZE, stroke = PT_STROKE, show.legend = legend) +
    scale_x_nm(step = X_STEP_B, top = xlim[2], bottom = xlim[1], minor = TRUE) +
    ggplot2::scale_y_continuous(limits = YL_B, breaks = unname(ROW_Y_B),
                                labels = if (is.null(y_labels)) NULL else y_labels,
                                expand = c(0, 0)) +
    ggplot2::scale_colour_manual(values = K_COL, breaks = KEY_B$key, labels = K_TEXT,
                                 drop = FALSE, name = NULL) +
    ggplot2::scale_fill_manual(values = K_FILL, breaks = KEY_B$key, labels = K_TEXT,
                               drop = FALSE, name = NULL) +
    ggplot2::scale_shape_manual(values = K_SHAPE, breaks = KEY_B$key, labels = K_TEXT,
                                drop = FALSE, name = NULL) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = x_title, y = NULL) +
    theme_nm(legend = "bottom", txt = PT_TXT, txt_title = PT_TITLE) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(lineheight = TITLE_LH),
                   legend.key.spacing.x = grid::unit(3, "mm"),
                   legend.justification = "left")
  if (is.null(y_labels)) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                            plot.margin = ggplot2::margin(1, 1, 1, 1.5, "mm"))
  } else {
    p <- p + ggplot2::theme(plot.margin = ggplot2::margin(1, 2, 1, 1, "mm"))
  }
  if (legend) {
    p <- p + ggplot2::guides(
      colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE),
      fill = ggplot2::guide_legend(ncol = 2, byrow = TRUE),
      shape = ggplot2::guide_legend(ncol = 2, byrow = TRUE))
  } else {
    p <- p + ggplot2::guides(colour = "none", fill = "none", shape = "none")
  }
  p
}
W_PANELS_B <- c(coef = diff(X_LIM_B$coef), diff = diff(X_LIM_B$diff)) * MM_PER_X
.panel_b <- function(variant) {
  rows <- unname(ROW_LAB_B[BLOCK_ORDER])
  if (variant == "pdf") rows <- .pdf_lab(rows)
  left  <- .forest_b(FR_B, CN_B, COL_OX, X_LIM_B$coef, X_TITLE_B[["coef"]], rows, TRUE)
  right <- .forest_b(FR_BD, CN_BD, "black", X_LIM_B$diff, X_TITLE_B[["diff"]], NULL, FALSE)
  patchwork::wrap_plots(left, right, ncol = 2) +
    patchwork::plot_layout(widths = grid::unit(W_PANELS_B, "mm"),
                           heights = grid::unit(PANEL_H_B, "mm"), guides = "collect") +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))) &
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
}
PANEL_B <- list(pdf = .panel_b("pdf"))

.natural <- function(pw) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(pw)
  c(width  = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
NEED_B <- .natural(PANEL_B$pdf)
PAGE_PT_B <- as.integer(ceiling(NEED_B * 72 / 25.4 - 1e-9))
names(PAGE_PT_B) <- c("w", "h")
PAGE_B <- (PAGE_PT_B + PT_EPS) * 25.4 / 72
FILES <- unlist(lapply(names(FIG_STEM), function(k) c(
  stats::setNames(file.path(OUT_FIGURES, paste0(FIG_STEM[[k]], ".pdf")), paste0(k, "_pdf_outputs")))))
PAGES <- list(a = PAGE_A, b = PAGE_B)
PANELS <- list(a = PANEL_A, b = PANEL_B)
.pdf_device <- function(filename, width, height, ...) {
  grDevices::pdf(filename, width = width, height = height, family = NM_FONT,
                 useDingbats = FALSE, compress = FALSE)
}
for (k in names(FIG_STEM)) {
  for (f in FILES[paste0(k, c("_pdf_outputs"))]) {
    ggplot2::ggsave(f, PANELS[[k]]$pdf, width = PAGES[[k]][[1]], height = PAGES[[k]][[2]],
                    units = "mm", device = .pdf_device)
  }
}
stopifnot(file.copy(FILES[["a_pdf_outputs"]], here::here("output", "panels", "edfig6a.pdf"), overwrite = TRUE))
stopifnot(file.copy(FILES[["b_pdf_outputs"]], here::here("output", "panels", "edfig6b.pdf"), overwrite = TRUE))

FRAMES <- list(ed_a = TILE, ed_a_e39 = TILE39, ed_b_coefficients = PF_B,
               ed_b_difference = PF_BD)
utils::write.csv(dplyr::bind_rows(list(ed_a = FRAMES$ed_a, ed_a_e39 = FRAMES$ed_a_e39), .id = "layer"), here::here("source_data", "edfig6a.csv"), row.names = FALSE)
utils::write.csv(dplyr::bind_rows(list(coefficients = FRAMES$ed_b_coefficients, difference = FRAMES$ed_b_difference), .id = "layer"), here::here("source_data", "edfig6b.csv"), row.names = FALSE)
