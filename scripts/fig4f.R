# Draws Fig. 4f and writes its source data.
source(here::here("R", "helpers", "x00_setup_packages.R"))

PATH_E49        <- file.path(DIR_RESULTS, "e49_signature_and_fig4g.rds")
OUT_FIGURES     <- DIR_FIGURES
FIG_STEM <- "E52_puma_bclxl_against_priority_26mm"

COHORTS   <- c("TCGA", "SCAN-B")
COH_LABEL <- c(TCGA = "TCGA-BRCA", `SCAN-B` = "SCAN-B")
COH_COL   <- c(TCGA = "#243642", `SCAN-B` = "#8FA3B0")
DRAW_ORDER <- c("SCAN-B", "TCGA")
MODEL <- list(instrument = "mitopps", estimator = "M_a",
              genes = c("BBC3", "BCL2L1"))

SIDE     <- 26
PT_EPS   <- 0.001
PT_TXT   <- 5
PT_TITLE <- 6
LINE_W   <- 0.55
PT_SIZE  <- 1.4
PT_STROKE <- 0.2
PT_EDGE  <- "grey20"
ZERO_COL <- "grey85"
X_STEP   <- 1
Y_STEP   <- 0.2
KEY_LEN  <- 2.5
KEY_GAP  <- 0.8
KEY_ABOVE <- 1.2
LAB_STEP <- 2.8
CAP_EM   <- 0.718
SOFT_HY  <- intToUtf8(173L)
X_TITLE  <- "OXPHOS priority\n(mitoPPS, SD)"
X_TITLE_GAP <- 2.4
X_TITLE_LH <- X_TITLE_GAP / (1.2 * PT_TITLE * 25.4 / 72)
Y_TITLE  <- quote(italic("BBC3:BCL2L1") ~ "(SD)")
e49 <- readRDS(PATH_E49)
SUM <- as.data.frame(e49$fig1i$summary)
DEC <- as.data.frame(e49$fig1i$deciles)
RES <- as.data.frame(e49$fig1i$residuals)

FITS <- e49$all_readouts_m3 %>%
  dplyr::filter(instrument == MODEL$instrument, estimator == MODEL$estimator,
                readout %in% MODEL$genes) %>%
  dplyr::select(cohort, readout, n, df_m3, b_OX_m3)

SLOPES <- dplyr::bind_rows(lapply(COHORTS, function(k) {
  r  <- RES[RES$cohort == k, ]
  s  <- SUM[SUM$cohort == k, ]
  f  <- FITS[FITS$cohort == k & FITS$readout == "BBC3", ]
  x  <- r$x_resid
  y  <- r$y_resid
  b  <- sum(x * y) / sum(x^2)
  e  <- y - b * x
  df <- f$df_m3
  se <- sqrt(sum(e^2) / df / sum(x^2))
  rr <- stats::cor(x, y)
  tibble::tibble(
    cohort = k, n = nrow(r), n_model = f$n, df = df,
    slope = s$slope, slope_lo = s$slope_lo, slope_hi = s$slope_hi,
    interval_source = s$interval_source, partial_r = s$partial_r,
    slope_from_residuals = b, r_from_residuals = rr,
    mean_x_resid = mean(x), mean_y_resid = mean(y),
    se = se, t = b / se, t_from_r = rr * sqrt(df / (1 - rr^2)),
    p = 2 * stats::pt(-abs(b / se), df))
}))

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
lab_signed <- function(x) {
  out <- lab_num(x)
  pos <- !is.na(x) & x > 0
  out[pos] <- paste0("+", out[pos])
  out
}

fmt_p <- function(p, exponent = c("full", "reduced")) {
  style <- c(full = "displaystyle", reduced = "scriptstyle")[[match.arg(exponent)]]
  vapply(p, function(v) {
    if (v >= 0.001) {
      return(sprintf("italic(P)=='%s'", formatC(signif(v, 2), format = "fg", digits = 2, flag = "#")))
    }
    if (v < 1e-300) return(sprintf("italic(P)<10^%s('-300')", style))
    e <- floor(log10(v))
    m <- signif(v / 10^e, 2)
    if (m >= 10) { m <- m / 10; e <- e + 1 }
    sprintf("italic(P)=='%s'%%*%%10^%s('%d')", format(m), style, e)
  }, character(1))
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

scale_y_nm <- function(step, top, bottom = 0, minor = FALSE, labels = lab_num, ...) {
  a <- .nm_axis(step, top, bottom, minor)
  ggplot2::scale_y_continuous(limits = a$limits, breaks = a$breaks, minor_breaks = a$minor_breaks,
                              guide = a$guide, expand = c(0, 0), labels = labels, ...)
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

DEC_DRAW <- DEC %>%
  dplyr::mutate(cohort = factor(cohort, levels = DRAW_ORDER)) %>%
  dplyr::arrange(cohort, decile)
SEG <- dplyr::bind_rows(lapply(COHORTS, function(k) {
  d <- DEC[DEC$cohort == k, ]
  b <- SLOPES$slope[SLOPES$cohort == k]
  tibble::tibble(cohort = k, x = min(d$x), xend = max(d$x),
                 y = b * min(d$x), yend = b * max(d$x), slope = b)
})) %>%
  dplyr::mutate(cohort = factor(cohort, levels = DRAW_ORDER)) %>%
  dplyr::arrange(cohort)

X_TOP <- ceiling(max(abs(c(DEC$x, SEG$x, SEG$xend))) / (X_STEP / 2) - 1e-9) * (X_STEP / 2)
Y_TOP <- ceiling(max(abs(c(DEC$y, SEG$y, SEG$yend))) / (Y_STEP / 2) - 1e-9) * (Y_STEP / 2)
XA <- .nm_axis(X_STEP, X_TOP, -X_TOP, TRUE)
YA <- .nm_axis(Y_STEP, Y_TOP, -Y_TOP, TRUE)
XL <- XA$limits
YL <- YA$limits

P_LAB <- fmt_p(SLOPES$p[match(COHORTS, SLOPES$cohort)])
LABELS <- list(
  pdf = sprintf("'%s'~~%s", gsub("-", SOFT_HY, COH_LABEL[COHORTS], fixed = TRUE), P_LAB))

.label_mm <- function(label) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- grid::textGrob(parse(text = label),
                      gp = grid::gpar(fontsize = PT_TXT, fontfamily = NM_FONT))
  c(w = grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE),
    h = grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE),
    d = grid::convertHeight(grid::grobDescent(g), "mm", valueOnly = TRUE))
}
LAB_MM <- t(vapply(LABELS$pdf, .label_mm, numeric(3)))

M_NM <- theme_nm()$plot.margin
ROW     <- rev(seq_along(COHORTS)) - 1
BASE_MM <- KEY_ABOVE + ROW * LAB_STEP
ASC_MM  <- LAB_MM[, "h"] - LAB_MM[, "d"]
CAP_MM  <- CAP_EM * PT_TXT * 25.4 / 72
TOP_MM  <- max(BASE_MM + ASC_MM) + as.numeric(M_NM)[1]

.panel <- function(variant, key = NULL) {
  ax <- lab_signed
  p <- ggplot2::ggplot(DEC_DRAW, ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = NM_LINE, colour = ZERO_COL) +
    ggplot2::geom_vline(xintercept = 0, linewidth = NM_LINE, colour = ZERO_COL) +
    ggplot2::geom_segment(data = SEG, ggplot2::aes(x = x, xend = xend, y = y,
                                                   yend = yend, colour = cohort),
                          linewidth = LINE_W, inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(fill = cohort), shape = 21, size = PT_SIZE,
                        stroke = PT_STROKE, colour = PT_EDGE) +
    ggplot2::scale_colour_manual(values = COH_COL, guide = "none") +
    ggplot2::scale_fill_manual(values = COH_COL, guide = "none") +
    scale_x_nm(step = X_STEP, top = XL[2], bottom = XL[1], minor = TRUE, labels = ax) +
    scale_y_nm(step = Y_STEP, top = YL[2], bottom = YL[1], minor = TRUE, labels = ax,
               oob = scales::oob_keep) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = X_TITLE, y = Y_TITLE) +
    theme_nm(legend = "none", txt = PT_TXT, txt_title = PT_TITLE) +
    ggplot2::theme(plot.margin = ggplot2::margin(TOP_MM, 2.5, 1, 1, "mm"),
                   axis.title.x = ggplot2::element_text(lineheight = X_TITLE_LH))
  if (!is.null(key)) {
    for (i in seq_along(COHORTS)) {
      k <- COHORTS[i]
      p <- p +
        ggplot2::annotate("segment", x = key$x_key[1], xend = key$x_key[2],
                          y = key$y_line[i], yend = key$y_line[i], colour = COH_COL[[k]],
                          linewidth = LINE_W) +
        ggplot2::annotate("text", x = key$x_text, y = key$y_text[i],
                          label = LABELS[[variant]][i], parse = TRUE, hjust = 0,
                          vjust = 0, size = pt(PT_TXT), family = NM_FONT,
                          colour = "black")
    }
  }
  p
}

.fixed <- function(p, w_mm, h_mm) {
  patchwork::wrap_plots(p) +
    patchwork::plot_layout(widths = grid::unit(w_mm, "mm"),
                           heights = grid::unit(h_mm, "mm"))
}
.natural <- function(pw) {
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(pw)
  c(width  = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}

MM_X <- diff(XL) / SIDE
MM_Y <- diff(YL) / SIDE
KEY <- list(
  x_key  = XL[1] + c(0, KEY_LEN) * MM_X,
  x_text = XL[1] + (KEY_LEN + KEY_GAP) * MM_X,
  y_text = unname(YL[2] + (BASE_MM - LAB_MM[, "d"]) * MM_Y),
  y_line = YL[2] + (BASE_MM + CAP_MM / 2) * MM_Y)

PANEL <- list(pdf = .fixed(.panel("pdf", KEY), SIDE, SIDE))

NEED <- .natural(PANEL$pdf)
PAGE_W_PT <- as.integer(ceiling(NEED[["width"]]  * 72 / 25.4 - 1e-9))
PAGE_H_PT <- as.integer(ceiling(NEED[["height"]] * 72 / 25.4 - 1e-9))
PAGE_W <- (PAGE_W_PT + PT_EPS) * 25.4 / 72
PAGE_H <- (PAGE_H_PT + PT_EPS) * 25.4 / 72
FILES <- c(
  pdf_outputs = file.path(OUT_FIGURES, paste0(FIG_STEM, ".pdf")))
.pdf_device <- function(filename, width, height, ...) {
  grDevices::pdf(filename, width = width, height = height, family = NM_FONT,
                 useDingbats = FALSE, compress = FALSE)
}
for (f in FILES[c("pdf_outputs")]) {
  ggplot2::ggsave(f, PANEL$pdf, width = PAGE_W, height = PAGE_H, units = "mm",
                  device = .pdf_device)
}
stopifnot(file.copy(FILES[["pdf_outputs"]], here::here("output", "panels", "fig4f.pdf"), overwrite = TRUE))

utils::write.csv(dplyr::bind_rows(list(deciles = DEC_DRAW, lines = SEG, slopes = SLOPES), .id = "layer"), here::here("source_data", "fig4f.csv"), row.names = FALSE)
