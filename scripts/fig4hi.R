# Draws Fig. 4h and 4i and writes their source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E45        <- file.path(DIR_RESULTS, "e45_fig4_human_panels.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- c(pcr = "E57_pcr_forest", metabric = "E57_metabric_survival_forest")

AXIS_MM  <- 26
PT_EPS   <- 0.001
PT_TXT   <- 5
PT_TITLE <- 6
CAP_EM   <- 0.718
COL_MARK <- "#243642"
NULL_COL <- "grey45"; NULL_LW <- 0.3
CI_LW    <- 0.4
PT_SIZE  <- 1.0; PT_STROKE <- 0.3
CIRCLE_MM <- (0.75 * (PT_SIZE * ggplot2::.pt + PT_STROKE * ggplot2::.stroke / 2) +
                0.75 * PT_STROKE * ggplot2::.stroke / 2) * 25.4 / 72
M_EDGE   <- 1
G_LAB    <- 1.5
KEY_ABOVE <- 1.2
KEY_STEP <- 2.8
KEY_GAP  <- 0.8
TITLE_GAP <- 2.4
TITLE_LH <- TITLE_GAP / (1.2 * PT_TITLE * 25.4 / 72)
SOFT_HY  <- intToUtf8(173L)

COL_OX <- COL_MARK
COL_PR <- "#8FA3B0"

Y_SEP   <- 1.9
Y_CUE   <- 0.28
Y_HEAD  <- 5.45
Y_LIM   <- c(0, 5.9)
KEY_LEVELS <- c("OXPHOS, m0", "OXPHOS, m1", "Proliferation, m1")
XLIM_PCR   <- c(0.5, 3.5)
BREAKS_PCR <- c(0.5, 0.75, 1, 1.5, 2, 3)
XLIM_MB    <- c(0.7, 1.6)
BREAKS_MB  <- c(0.75, 1, 1.25, 1.5)
CUE_IN  <- 1.04
CUE_OUT <- 1.10
TEXT <- list(
  pcr = list(title    = "Pathological complete response",
             head     = "Cohort\nn / pCR",
             con_head = "Proliferation / OXPHOS\nratio of ORs (95% CI)",
             x_title  = "Odds ratio for pCR\nper within-cohort SD",
             cue      = c("lower pCR", "higher pCR")),
  metabric = list(title    = "Breast-cancer-specific survival",
                  head     = "METABRIC\nn / BC deaths",
                  con_head = "Proliferation / OXPHOS\nratio of HRs (95% CI)",
                  x_title  = "Hazard ratio for breast-cancer death\nper within-cohort SD",
                  cue      = c("longer survival", "shorter survival")))
TXT_COL  <- "black"
CUE_COL  <- "grey30"
RULE_COL <- "grey75"; RULE_LW <- 0.25

KEY_TEXT <- c("OXPHOS, m0"        = "OXPHOS",
              "OXPHOS, m1"        = "OXPHOS, adjusted for proliferation",
              "Proliferation, m1" = "Proliferation, adjusted for OXPHOS")
KEY_FILL <- c("OXPHOS, m0" = "white", "OXPHOS, m1" = COL_OX, "Proliferation, m1" = COL_PR)
KEY_LINE <- c("OXPHOS, m0" = COL_OX, "OXPHOS, m1" = COL_OX, "Proliferation, m1" = COL_PR)

S_MM      <- 5.6
PANEL_H   <- Y_LIM[2] * S_MM
CON_GAP   <- 2.0
LINE_STEP <- 1.2 * PT_TXT * 25.4 / 72
I2_STEP   <- LINE_STEP + 0.4
TITLE_ABOVE <- 3.2
CUE_UP    <- 1.0
ARROW_MM  <- 0.8
CUE_LW    <- 0.25
CONN_LW   <- 0.12
CONN_LTY  <- "dashed"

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

.txt_mm <- function(labels, size_pt, parse = FALSE) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  t(vapply(labels, function(s) {
    lab <- if (parse) parse(text = s) else s
    g <- grid::textGrob(lab, gp = grid::gpar(fontsize = size_pt, fontfamily = NM_FONT))
    c(w = grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE),
      h = grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE),
      d = grid::convertHeight(grid::grobDescent(g), "mm", valueOnly = TRUE))
  }, numeric(3)))
}
CAP_MM <- function(size_pt) CAP_EM * size_pt * 25.4 / 72

.wrap <- function(p) {
  patchwork::wrap_plots(p) +
    patchwork::plot_layout(widths = grid::unit(AXIS_MM, "mm"),
                           heights = grid::unit(PANEL_H, "mm")) +
    patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)))
}
.natural <- function(pw) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(pw)
  c(width  = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
.pdf_device <- function(filename, width, height, ...) {
  grDevices::pdf(filename, width = width, height = height, family = NM_FONT,
                 useDingbats = FALSE, compress = FALSE)
}
.hy <- function(s) gsub("-", SOFT_HY, s, fixed = TRUE)
e45 <- readRDS(PATH_E45)
PF <- as.data.frame(e45$plot_frame)
CC <- as.data.frame(e45$contrast_column)
for (p in c("pCR", "METABRIC")) {
  d <- PF[PF$panel == p, ]
  lim <- if (p == "pCR") XLIM_PCR else XLIM_MB
}

CAP <- CAP_MM(PT_TXT)
.measure <- function(d) {
  m <- t(vapply(seq_len(nrow(d)), function(i) {
    .txt_mm(if (d$parse[i]) d$label[i] else .hy(d$label[i]), d$size_pt[i],
            parse = d$parse[i])[1, ]
  }, numeric(3)))
  d$w <- unname(m[, 1]); d$h <- unname(m[, 2]); d$d <- unname(m[, 3])
  d
}
.text <- function(role, label, base, colour = "black", size_pt = PT_TXT, hjust = 0,
                  parse = FALSE) {
  tibble::tibble(role = role, label = label, base = base, colour = colour,
                 size_pt = size_pt, hjust = hjust, parse = parse)
}

.layout <- function(p) {
  tx   <- TEXT[[p]]
  fp   <- c(pcr = "pCR", metabric = "METABRIC")[[p]]
  xlim <- if (p == "pcr") XLIM_PCR else XLIM_MB
  brk  <- if (p == "pcr") BREAKS_PCR else BREAKS_MB
  keys <- if (p == "pcr") KEY_LEVELS else KEY_LEVELS[2:3]
  rows <- as.data.frame(e45$rows[[p]])
  mk   <- PF[PF$panel == fp, ]
  con  <- CC[CC$panel == fp, ]

  yc  <- rows$y * S_MM
  step <- ifelse(rows$row_key == "Pooled", I2_STEP, LINE_STEP)
  b1  <- yc + (step - CAP) / 2
  hb1 <- Y_HEAD * S_MM + (LINE_STEP - CAP) / 2
  head <- strsplit(tx$head, "\n", fixed = TRUE)[[1]]
  lab <- dplyr::bind_rows(
    .text("row", rows$label, b1),
    .text("row_n", rows$sub[!is.na(rows$sub)], b1[!is.na(rows$sub)] - LINE_STEP, TXT_COL),
    .text("head", head, hb1 - c(0, LINE_STEP)))
  if (p == "pcr") {
    pool <- mk[mk$row_key == "Pooled", ]
    i2 <- round(pool$I2[match(KEY_LEVELS, pool$key)])
    lab <- dplyr::bind_rows(lab, .text(
      "i2", sprintf("italic(I)^displaystyle('2')*' %s%%, %s%%, %s%%'", i2[1], i2[2], i2[3]),
      b1[rows$row_key == "Pooled"] - I2_STEP, TXT_COL, parse = TRUE))
  }
  lab <- .measure(lab)
  chead <- strsplit(tx$con_head, "\n", fixed = TRUE)[[1]]
  cn <- .measure(dplyr::bind_rows(
    .text("con_head", chead, hb1 - c(0, LINE_STEP), hjust = 0.5),
    .text("contrast", con$label, con$y_row * S_MM - CAP / 2, hjust = 0.5)))
  x_data <- M_EDGE + max(lab$w) + G_LAB
  w_con  <- max(cn$w)
  x_con  <- x_data + AXIS_MM + CON_GAP + w_con / 2
  x_conr <- x_data + AXIS_MM + CON_GAP + w_con
  lab$x_mm <- M_EDGE
  cn$x_mm  <- x_con
  x_at  <- function(mm) xlim[1] * (xlim[2] / xlim[1])^((mm - x_data) / AXIS_MM)
  mm_of <- function(r) x_data + log(r / xlim[1]) / log(xlim[2] / xlim[1]) * AXIS_MM

  nk <- length(keys)
  kt <- .measure(.text("key", unname(KEY_TEXT[keys]),
                       PANEL_H + KEY_ABOVE + (rev(seq_len(nk)) - 1) * KEY_STEP))
  kt$x_mm <- M_EDGE + CIRCLE_MM + KEY_GAP
  key_mk <- tibble::tibble(key = keys, x = x_at(M_EDGE + CIRCLE_MM / 2),
                           y = kt$base + CAP / 2, x_mm = M_EDGE + CIRCLE_MM / 2,
                           fill = unname(KEY_FILL[keys]), line = unname(KEY_LINE[keys]))
  ttl <- .measure(.text("title", tx$title, max(kt$base) + TITLE_ABOVE, size_pt = PT_TITLE))
  ttl$x_mm <- M_EDGE

  y_cue <- Y_CUE * S_MM
  cue <- tibble::tibble(x = c(1 / CUE_IN, CUE_IN), xend = c(xlim[1] * CUE_OUT, xlim[2] / CUE_OUT),
                        y = y_cue)
  cue_t <- .measure(.text("cue", tx$cue, y_cue + CUE_UP, TXT_COL, hjust = c(1, 0)))
  cue_t$x_mm <- mm_of(c(1 / CUE_IN, CUE_IN))

  marks <- tibble::tibble(row_key = mk$row_key, key = mk$key, term = mk$term, rung = mk$rung,
                          ratio = mk$ratio, lo = mk$ratio_lo, hi = mk$ratio_hi,
                          y = mk$y_mark * S_MM, fill = unname(KEY_FILL[mk$key]),
                          line = unname(KEY_LINE[mk$key])) %>%
    dplyr::mutate(x_mm = mm_of(ratio), lo_mm = mm_of(lo), hi_mm = mm_of(hi))
  rule <- tibble::tibble(x = xlim[1], xend = x_at(x_conr), y = Y_SEP * S_MM)
  conn <- tibble::tibble(row_key = character(), x = numeric(), y = numeric(),
                         xend = numeric(), yend = numeric())
  if (p == "pcr") {
    m0 <- marks[marks$key == "OXPHOS, m0", ]
    m1 <- marks[marks$key == "OXPHOS, m1", ]
    m1 <- m1[match(m0$row_key, m1$row_key), ]
    conn <- tibble::tibble(row_key = m0$row_key, x = m0$ratio, y = m0$y,
                           xend = m1$ratio, yend = m1$y)
  }

  text <- dplyr::bind_rows(lab, cn, kt, ttl, cue_t) %>%
    dplyr::mutate(x = x_at(x_mm), y = base - ifelse(parse, d, 0),
                  x0_mm = x_mm - hjust * w, x1_mm = x0_mm + w,
                  y0_mm = base - d, y1_mm = ifelse(parse, base - d + h, base + h))
  top <- max(ttl$base) - PANEL_H + ttl$h + M_EDGE
  list(p = p, fp = fp, xlim = xlim, breaks = brk, keys = keys, x_title = tx$x_title,
       marks = marks, conn = conn, key_marks = key_mk, cue = cue, rule = rule, text = text,
       x_at = x_at, mm_of = mm_of,
       mm = c(data_left = x_data, con_centre = x_con, con_right = x_conr, top = top,
              right = CON_GAP + w_con + M_EDGE, label_w = max(lab$w), con_w = w_con))
}
LAY <- list(pcr = .layout("pcr"), metabric = .layout("metabric"))

.panel <- function(L, variant) {
  hy <- function(s) .hy(s)
  tp <- L$text[!L$text$parse, ]
  tp$label <- hy(tp$label)
  te <- L$text[L$text$parse, ]
  g <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = 1, colour = NULL_COL, linewidth = NULL_LW) +
    ggplot2::geom_segment(data = L$rule, ggplot2::aes(x = x, xend = xend, y = y, yend = y),
                          colour = RULE_COL, linewidth = RULE_LW)
  if (nrow(L$conn)) {
    g <- g + ggplot2::geom_segment(data = L$conn,
                                   ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
                                   colour = COL_OX, linewidth = CONN_LW, linetype = CONN_LTY)
  }
  g <- g +
    ggplot2::geom_segment(data = L$marks, ggplot2::aes(x = lo, xend = hi, y = y, yend = y,
                                                       colour = line), linewidth = CI_LW) +
    ggplot2::geom_point(data = L$marks, ggplot2::aes(x = ratio, y = y, colour = line, fill = fill),
                        shape = 21, size = PT_SIZE, stroke = PT_STROKE) +
    ggplot2::geom_point(data = L$key_marks, ggplot2::aes(x = x, y = y, colour = line, fill = fill),
                        shape = 21, size = PT_SIZE, stroke = PT_STROKE) +
    ggplot2::geom_segment(data = L$cue, ggplot2::aes(x = x, xend = xend, y = y, yend = y),
                          colour = CUE_COL, linewidth = CUE_LW, arrow.fill = CUE_COL,
                          arrow = grid::arrow(length = grid::unit(ARROW_MM, "mm"),
                                              type = "closed")) +
    ggplot2::geom_text(data = tp, ggplot2::aes(x = x, y = y, label = label, hjust = hjust,
                                               size = pt(size_pt), colour = colour),
                       vjust = 0, family = NM_FONT)
  if (nrow(te)) {
    g <- g + ggplot2::geom_text(data = te, ggplot2::aes(x = x, y = y, label = label, hjust = hjust,
                                                        size = pt(size_pt), colour = colour),
                                vjust = 0, family = NM_FONT, parse = TRUE)
  }
  g +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(transform = "log10", limits = L$xlim, breaks = L$breaks,
                                labels = lab_num(L$breaks), expand = c(0, 0),
                                oob = scales::oob_keep) +
    ggplot2::scale_y_continuous(limits = c(0, PANEL_H), breaks = NULL, expand = c(0, 0),
                                oob = scales::oob_keep) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = hy(L$x_title), y = NULL) +
    theme_nm(legend = "none", txt = PT_TXT, txt_title = PT_TITLE) +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(lineheight = TITLE_LH),
                   plot.margin = ggplot2::margin(L$mm[["top"]], L$mm[["right"]], M_EDGE,
                                                 L$mm[["data_left"]], "mm"))
}
PANEL <- lapply(LAY, function(L) list(pdf = .wrap(.panel(L, "pdf"))))

PAGE_PT <- list(); PAGE <- list()
for (p in names(LAY)) {
  need <- .natural(PANEL[[p]]$pdf) * 72 / 25.4
  pad  <- (ceiling(need - 1e-9) - need) * 25.4 / 72
  LAY[[p]]$mm[["top"]]   <- LAY[[p]]$mm[["top"]] + pad[[2]]
  LAY[[p]]$mm[["right"]] <- LAY[[p]]$mm[["right"]] + pad[[1]]
  PANEL[[p]] <- list(pdf = .wrap(.panel(LAY[[p]], "pdf")))
  got <- .natural(PANEL[[p]]$pdf) * 72 / 25.4
  pp <- as.integer(round(got))
  names(pp) <- c("w", "h")
  PAGE_PT[[p]] <- pp
  PAGE[[p]] <- (pp + PT_EPS) * 25.4 / 72
}

FILES <- lapply(stats::setNames(names(LAY), names(LAY)), function(p) c(
  pdf_outputs = file.path(OUT_FIGURES, paste0(FIG_STEM[[p]], ".pdf"))))
for (p in names(LAY)) {
  for (f in FILES[[p]][c("pdf_outputs")]) {
    ggplot2::ggsave(f, PANEL[[p]]$pdf, width = PAGE[[p]][["w"]], height = PAGE[[p]][["h"]],
                    units = "mm", device = .pdf_device)
  }
}
stopifnot(file.copy(FILES[["pcr"]][["pdf_outputs"]], here::here("output", "panels", "fig4h.pdf"), overwrite = TRUE))
stopifnot(file.copy(FILES[["metabric"]][["pdf_outputs"]], here::here("output", "panels", "fig4i.pdf"), overwrite = TRUE))

DRAWN <- dplyr::bind_rows(lapply(LAY, function(L) L$marks %>%
  dplyr::mutate(panel = L$p, .before = 1) %>% dplyr::select(-fill, -line) %>%
  dplyr::mutate(paint = ifelse(key == "OXPHOS, m0", "open dark slate",
                               ifelse(key == "OXPHOS, m1", "dark slate", "mid slate")),
                key_text = unname(KEY_TEXT[key]))))
CONTRAST <- dplyr::bind_rows(lapply(LAY, function(L) L$text %>%
  dplyr::filter(role == "contrast") %>%
  dplyr::transmute(panel = L$p, label, base_mm = base)))
e40 <- readRDS(file.path(DIR_RESULTS, "e40_ladder.rds"))
e43 <- readRDS(file.path(DIR_RESULTS, "e43_proliferation_coefficient.rds"))
e44 <- readRDS(file.path(DIR_RESULTS, "e44_contrast_test.rds"))
POOL_COHORTS <- c("GSE25066", "GSE194040", "GSE164458")
.tau2 <- function(est, se) {
  w <- 1 / se^2
  Q <- sum(w * (est - sum(w * est) / sum(w))^2)
  max(0, (Q - (length(est) - 1)) / (sum(w) - sum(w^2) / sum(w)))
}
.pool <- function(layer, row_key, key, label, plotted, m, est, se) tibble::tibble(
  layer = layer, row_key = row_key, key = key, label = label, plotted = plotted,
  fe_ratio = exp(m$fe_estimate), fe_lo = exp(m$fe_ci_lo), fe_hi = exp(m$fe_ci_hi),
  re_ratio = exp(m$re_estimate), re_lo = exp(m$re_ci_lo), re_hi = exp(m$re_ci_hi),
  I2 = m$I2, tau2 = .tau2(est, se))
.plotted <- function(k) PF$summary[PF$panel == "pCR" & PF$row_key == "Pooled" & PF$key == k]
ox_ <- function(rg) e40$pcr[e40$pcr$rung == rg, ][match(POOL_COHORTS, e40$pcr$cohort[e40$pcr$rung == rg]), ]
pr_ <- t(vapply(POOL_COHORTS, function(cn) summary(e43$fits[[cn]])$coefficients["PROLIF", 1:2], numeric(2)))
con_ <- e44$pcr[match(POOL_COHORTS, e44$pcr$set), ]
pcc_ <- CC[CC$panel == "pCR" & CC$row_key == "Pooled", ]
POOLED <- dplyr::bind_rows(
  .pool("marks", "Pooled", "OXPHOS, m0", NA_character_, .plotted("OXPHOS, m0"),
        e40$meta[e40$meta$rung == "m0", ], ox_("m0")$estimate, ox_("m0")$se),
  .pool("marks", "Pooled", "OXPHOS, m1", NA_character_, .plotted("OXPHOS, m1"),
        e40$meta[e40$meta$rung == "m1", ], ox_("m1")$estimate, ox_("m1")$se),
  .pool("marks", "Pooled", "Proliferation, m1", NA_character_, .plotted("Proliferation, m1"),
        e43$meta[e43$meta$term == "PROLIF", ], pr_[, 1], pr_[, 2]),
  .pool("contrast", NA_character_, NA_character_, pcc_$label, pcc_$summary,
        e44$meta, con_$delta, con_$se))
utils::write.csv(dplyr::left_join(dplyr::bind_rows(list(marks = DRAWN[DRAWN$panel == "pcr", ], contrast = CONTRAST[CONTRAST$panel == "pcr", ]), .id = "layer"), POOLED, by = c("layer", "row_key", "key", "label")), here::here("source_data", "fig4h.csv"), row.names = FALSE)
utils::write.csv(dplyr::bind_rows(list(marks = DRAWN[DRAWN$panel == "metabric", ], contrast = CONTRAST[CONTRAST$panel == "metabric", ]), .id = "layer"), here::here("source_data", "fig4i.csv"), row.names = FALSE)
