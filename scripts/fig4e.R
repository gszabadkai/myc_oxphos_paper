# Draws Fig. 4e and writes its source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E49 <- file.path(DIR_RESULTS, "e49_signature_and_fig4g.rds")
FIG <- c(fig4g = "E50_bcl2_family_heatmap_level",
         ed_e  = "E50_bcl2_family_heatmap_priority",
         ed_f  = "E50_bcl2_family_heatmap_reference_score",
         ed_g  = "E50_signature_strips",
         ed_h  = "E50_raw_beside_adjusted")

COHORTS <- c("TCGA", "SCAN-B")
TERMS   <- c("OX", "MYC", "PROLIF")
TERM_TITLE <- c(OX = "OXPHOS", MYC = "MYC activity", PROLIF = "Proliferation")
EST_REF <- "M_a"
COEF_COL <- c(OX = "b_OX_m3", MYC = "b_MYC_m3", PROLIF = "b_PR")

GROUPS <- list(Effectors = c("BAX", "BAK1", "BOK"),
               Activators = c("BID", "BBC3", "BCL2L11"),
               Sensitisers = c("BAD", "PMAIP1", "BMF", "BIK"),
               `Anti-apoptotic` = c("MCL1", "BCL2L2", "BCL2A1", "BCL2",
                                    "BCL2L1"))
FIFTEEN   <- unlist(GROUPS, use.names = FALSE)
SIG_ROW   <- "S6"
SIG_LABEL <- "Signature"

PANELS <- tibble::tribble(
  ~panel,  ~estimator, ~instrument, ~e49_display,
  "ed_f",  EST_REF,    "gsva",      "ed_f_a")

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
COH_GAP  <- 1.2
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
MINUS_U  <- "\u2212"
SOFT_HY  <- "\u00ad"
HJ <- c(start = 0, middle = 0.5, end = 1)

e49 <- readRDS(PATH_E49)
.panel_values <- function(est, inst) {
  X <- e49$all_readouts_m3 %>%
    dplyr::filter(estimator == est, instrument == inst,
                  readout %in% c(FIFTEEN, SIG_ROW))
  dplyr::bind_rows(lapply(TERMS, function(tm) X %>%
    dplyr::transmute(readout, cohort, term = tm,
                     value = .data[[COEF_COL[[tm]]]], void)))
}
VALS <- lapply(stats::setNames(PANELS$panel, PANELS$panel), function(p) {
  r <- PANELS[PANELS$panel == p, ]
  .panel_values(r$estimator, r$instrument)
})

.lim_rule <- function(v) ceiling(max(abs(v)) * 10 - 1e-9) / 10
ALL_V <- unlist(lapply(VALS, `[[`, "value"), use.names = FALSE)
L_HM  <- .lim_rule(ALL_V)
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
.val_ascii <- function(v) {
  s <- sprintf("%+.1f", v)
  s[s %in% c("+0.0", "-0.0")] <- "0"
  s
}
.val_uni <- function(v) sub("^-", MINUS_U, .val_ascii(v))
.to_pdf  <- function(u) gsub(MINUS_U, "-", gsub("-", SOFT_HY, u, fixed = TRUE),
                             fixed = TRUE)
.lin1 <- function(u) ifelse(u <= 0.04045, u / 12.92, ((u + 0.055) / 1.055)^2.4)
.lum <- function(h) {
  m <- grDevices::col2rgb(h) / 255
  as.numeric(0.2126 * .lin1(m[1, ]) + 0.7152 * .lin1(m[2, ]) +
               0.0722 * .lin1(m[3, ]))
}
.contrast <- function(a, b) {
  la <- .lum(a)
  lb <- .lum(b)
  (pmax(la, lb) + 0.05) / (pmin(la, lb) + 0.05)
}
.ink <- function(h) ifelse(.contrast(h, "#FFFFFF") > .contrast(h, "#000000"),
                           "#FFFFFF", "#000000")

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

.layout <- function(V, L, panel) {
  rows <- tibble::tibble(
    readout = c(FIFTEEN, SIG_ROW),
    group = c(rep(names(GROUPS), lengths(GROUPS)), SIG_LABEL)) %>%
    dplyr::mutate(k = dplyr::row_number(),
                  g = match(group, c(names(GROUPS), SIG_LABEL)),
                  label = ifelse(readout == SIG_ROW, SIG_LABEL, readout),
                  face = ifelse(readout == SIG_ROW, 1L, 3L),
                  role = ifelse(readout == SIG_ROW, "signature", "gene"))
  lab_w <- max(.text_w(.to_pdf(rows$label), PT_TXT, rows$face))
  X0 <- MARGIN[["left"]] + lab_w + LAB_GAP
  Y_SCORE <- MARGIN[["top"]] + CAP * PT_HEAD
  Y_COH <- Y_SCORE + DESC * PT_HEAD + HEAD_GAP + CAP * PT_TXT
  Y0 <- Y_COH + COH_GAP
  rows <- rows %>%
    dplyr::mutate(y = Y0 + (k - 1) * CELL_H + pmin(g - 1L, 3L) * GAP +
                    (g == 5L) * GAP_SIG)
  cols <- tidyr::expand_grid(term = TERMS, cohort = COHORTS) %>%
    dplyr::mutate(b = match(term, TERMS), c = match(cohort, COHORTS),
                  x = X0 + (b - 1) * (2 * CELL_W + GAP) + (c - 1) * CELL_W)
  X1 <- max(cols$x) + CELL_W
  rects <- V %>%
    dplyr::inner_join(rows %>% dplyr::select(readout, y), by = "readout") %>%
    dplyr::inner_join(cols %>% dplyr::select(term, cohort, x),
                      by = c("term", "cohort")) %>%
    dplyr::arrange(match(readout, rows$readout), match(term, TERMS),
                   match(cohort, COHORTS)) %>%
    dplyr::mutate(w = CELL_W, h = CELL_H, fill = .fill_hex(value, L),
                  ink = .ink(fill), contrast = .contrast(fill, ink))
  grp <- rows %>% dplyr::filter(g <= 4L) %>% dplyr::group_by(group) %>%
    dplyr::summarise(mid = (min(y) + max(y) + CELL_H) / 2, .groups = "drop") %>%
    dplyr::arrange(match(group, names(GROUPS)))
  blocks <- cols %>% dplyr::group_by(term) %>%
    dplyr::summarise(x = min(x) + CELL_W, .groups = "drop") %>%
    dplyr::arrange(match(term, TERMS))
  XG <- X1 + GRP_GAP
  XB <- XG + max(.text_w(c("Effectors", "Activators"), PT_TXT, 1L)) + KEY_GAP
  Y_TITLE <- Y0 + CAP * PT_TXT
  YB_TOP  <- Y_TITLE + DESC * PT_TXT + TITLE_GAP
  YB_BOT  <- YB_TOP + BAR_H
  TICKS   <- c(-L, -L / 2, 0, L / 2, L)
  y_tick  <- YB_BOT - (TICKS + L) / (2 * L) * BAR_H
  texts <- dplyr::bind_rows(
    .txt("value", rects$x + CELL_W / 2, rects$y + CELL_H / 2 + CAP * PT_TXT / 2,
         "middle", PT_TXT, 1L, .val_uni(rects$value), rects$ink,
         paste(rects$readout, rects$term, rects$cohort)),
    .txt(rows$role, X0 - LAB_GAP, rows$y + CELL_H / 2 + CAP * PT_TXT / 2, "end",
         PT_TXT, rows$face, rows$label, key = rows$readout),
    .txt("group", XG, grp$mid + CAP * PT_TXT / 2, "start", PT_TXT, 1L,
         grp$group, key = grp$group),
    .txt("cohort", cols$x + CELL_W / 2, Y_COH, "middle", PT_TXT, 1L,
         cols$cohort, key = paste(cols$term, cols$cohort)),
    .txt("score", blocks$x, Y_SCORE, "middle", PT_HEAD, 1L,
         unname(TERM_TITLE[blocks$term]), key = blocks$term),
    .txt("bar_title", XB, Y_TITLE, "start", PT_TXT, 1L, "SD per SD"),
    .txt("tick", XB + BAR_W + TICKLAB_GAP, y_tick + CAP * PT_TXT / 2, "start",
         PT_TXT, 1L, sub("^-", MINUS_U, lab_signed(TICKS)),
         key = sprintf("%+.2f", TICKS))) %>%
    dplyr::mutate(label_pdf = .to_pdf(label_uni),
                  width = .text_w(label_pdf, size, face),
                  left = x - unname(HJ[anchor]) * width,
                  right = left + width,
                  top = y - CAP * size, bottom = y + DESC * size)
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
  list(panel = panel, L = L, rows = rows, cols = cols, rects = rects,
       texts = texts, bar = bar, stops = stops, ticks = ticks,
       size = c(W = W, H = H), x0 = X0, x1 = X1, y0 = Y0)
}

.check_layout <- function(lay, label) {
  r <- lay$rects
  tx <- lay$texts
  rows <- lay$rows
  ry <- rows %>% dplyr::arrange(k) %>%
    dplyr::mutate(gap = dplyr::lead(y) - (y + CELL_H), g_next = dplyr::lead(g))
  within  <- ry$gap[!is.na(ry$gap) & ry$g == ry$g_next]
  between <- ry$gap[!is.na(ry$gap) & ry$g != ry$g_next & ry$g_next <= 4L]
  before  <- ry$gap[!is.na(ry$gap) & ry$g_next == 5L]
  cx <- lay$cols %>% dplyr::arrange(b, c) %>%
    dplyr::mutate(gap = dplyr::lead(x) - (x + CELL_W), b_next = dplyr::lead(b))
  in_block <- cx$gap[!is.na(cx$gap) & cx$b == cx$b_next]
  across   <- cx$gap[!is.na(cx$gap) & cx$b != cx$b_next]
  exp_size <- ifelse(tx$role == "score", PT_HEAD, PT_TXT)
  vt <- tx %>% dplyr::filter(role == "value")
  m <- match(vt$key, paste(r$readout, r$term, r$cohort))
  printed <- as.numeric(sub(MINUS_U, "-", vt$label_uni, fixed = TRUE))
  dev <- abs(printed - r$value[m])
  inside <- vt$left >= r$x[m] + 1 & vt$right <= r$x[m] + CELL_W - 1 &
    vt$top >= r$y[m] & vt$bottom <= r$y[m] + CELL_H
  ct <- tx %>% dplyr::filter(role %in% c("cohort", "score"))
  ov <- outer(seq_len(nrow(tx)), seq_len(nrow(tx)), function(i, j)
    tx$left[i] < tx$right[j] & tx$left[j] < tx$right[i] &
      tx$top[i] < tx$bottom[j] & tx$top[j] < tx$bottom[i])
  n_ov <- sum(ov[upper.tri(ov)])
  bb <- lay$bar
  hit_bar <- tx$left < bb$x + bb$w & bb$x < tx$right &
    tx$top < bb$y + bb$h & bb$y < tx$bottom
  lab <- tx[tx$role != "value", ]
  cc <- outer(seq_len(nrow(lab)), seq_len(nrow(r)), function(i, k)
    lab$left[i] < r$x[k] + CELL_W & r$x[k] < lab$right[i] &
      lab$top[i] < r$y[k] + CELL_H & r$y[k] < lab$bottom[i])
  cell_hits <- sum(cc)
  W <- lay$size[["W"]]
  H <- lay$size[["H"]]
  tk <- tx %>% dplyr::filter(role == "tick")
  st <- lay$stops
  invisible(TRUE)
}

LAY <- list()
for (p in PANELS$panel) {
  LAY[[p]] <- .layout(VALS[[p]], L_HM, p)
  .check_layout(LAY[[p]], p)
}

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
                    hjust = unname(HJ[tx$anchor[i]]), vjust = 0,
                    gp = grid::gpar(fontfamily = FONT, fontsize = tx$size[i],
                                    fontface = tx$face[i], col = tx$ink[i]))
  }
  invisible(TRUE)
}
.write_pdf <- function(lay, file, title) {
  grDevices::pdf(file, width = lay$size[["W"]] / 72,
                 height = lay$size[["H"]] / 72, family = FONT,
                 useDingbats = FALSE, compress = FALSE, title = title)
  on.exit(grDevices::dev.off(), add = TRUE)
  .draw(lay, "pdf")
}

.fig_base <- function(dir, stem) {
  file.path(dir, stem)
}
for (p in PANELS$panel) {
  stem <- FIG[[p]]
  for (dir in c(DIR_FIGURES)) {
    base <- .fig_base(dir, stem)
    .write_pdf(LAY[[p]], paste0(base, ".pdf"), stem)
  }
}
stopifnot(file.copy(paste0(.fig_base(DIR_FIGURES, FIG[["ed_f"]]), ".pdf"), here::here("output", "panels", "fig4e.pdf"), overwrite = TRUE))

CELLS_OUT <- dplyr::bind_rows(lapply(names(LAY), function(p) LAY[[p]]$rects %>%
  dplyr::transmute(panel = p, readout, cohort, term, value,
                   printed = .val_ascii(value), fill, ink,
                   contrast = round(contrast, 3))))
utils::write.csv(CELLS_OUT[CELLS_OUT$panel == "ed_f", ], here::here("source_data", "fig4e.csv"), row.names = FALSE)
